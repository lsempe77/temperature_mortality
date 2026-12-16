"""
Process SRAG (influenza) data and CAMS (pollution) data for confounding analysis.

Reads raw SRAG files (CSV 2010-2018, Parquet 2019-2024) from temp_srag/,
filters elderly (60+), maps to intermediate regions using municipality mapping,
aggregates to daily counts, and saves as parquet.

Also maps CAMS state-level pollution data to intermediate regions.

Outputs:
  - phase0_data_prep/results/influenza_daily_by_intermediate_region.parquet
  - phase0_data_prep/results/cams_intermediate_daily.parquet
"""

import sys
import os
from pathlib import Path

# Force UTF-8 output
if sys.stdout.encoding != 'utf-8':
    sys.stdout.reconfigure(encoding='utf-8')

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import numpy as np
from datetime import datetime

# Paths
SCRIPT_DIR = Path(__file__).parent
DOWNLOADS_DIR = SCRIPT_DIR / 'downloads'
TEMP_SRAG_DIR = DOWNLOADS_DIR / 'temp_srag'
RESULTS_DIR = SCRIPT_DIR / 'results'

print(f"Script dir: {SCRIPT_DIR}", flush=True)
print(f"SRAG dir: {TEMP_SRAG_DIR}", flush=True)
print(f"Results dir: {RESULTS_DIR}", flush=True)


def decode_age_csv(nu_idade_n):
    """Decode age from CSV format: 4042 = type 4 (years), value 42."""
    try:
        val = int(nu_idade_n)
    except (ValueError, TypeError):
        return np.nan
    
    age_type = val // 1000  # 1=hours, 2=days, 3=months, 4=years
    age_value = val % 1000
    
    if age_type == 4:
        return float(age_value)
    elif age_type == 3:
        return age_value / 12.0
    elif age_type == 2:
        return age_value / 365.25
    elif age_type == 1:
        return age_value / (365.25 * 24)
    else:
        return np.nan


def decode_age_parquet(tp_idade, nu_idade_n):
    """Decode age from parquet format with separate TP_IDADE column.
    
    In SRAG parquet files (2019+), TP_IDADE uses:
      1 = Dia(s) / Days
      2 = Mes(es) / Months
      3 = Ano(s) / Years
    This differs from the CSV encoded format where 4 = years.
    """
    try:
        tp = int(tp_idade)
        val = int(nu_idade_n)
    except (ValueError, TypeError):
        return np.nan
    
    if tp == 3:  # years
        return float(val)
    elif tp == 2:  # months
        return val / 12.0
    elif tp == 1:  # days
        return val / 365.25
    else:
        return np.nan


def parse_date_flexible(date_str):
    """Parse dates in various formats (DD/MM/YYYY, YYYY-MM-DD, etc.)."""
    if pd.isna(date_str) or str(date_str).strip() == '':
        return pd.NaT
    
    date_str = str(date_str).strip()
    
    for fmt in ['%d/%m/%Y', '%Y-%m-%d', '%Y-%m-%d %H:%M:%S']:
        try:
            return pd.Timestamp(datetime.strptime(date_str, fmt))
        except ValueError:
            continue
    return pd.NaT


def load_municipality_mapping():
    """Load municipality to intermediate region mapping."""
    map_file = RESULTS_DIR / 'municipality_to_all_regions_map.csv'
    print(f"Loading municipality mapping from {map_file}...", flush=True)
    
    df = pd.read_csv(map_file)
    # Create 6-digit code for matching (IBGE codes are 7 digits, SRAG uses 6)
    df['code_muni_6'] = df['code_muni'].astype(str).str[:6].astype(int)
    
    # Create map: 6-digit muni code -> intermediate_code
    muni_to_intermediate = dict(zip(df['code_muni_6'], df['intermediate_code']))
    
    # Also create state -> intermediate codes map for CAMS
    state_to_intermediates = df.groupby('abbrev_state')['intermediate_code'].unique().to_dict()
    
    print(f"  Loaded {len(muni_to_intermediate)} municipalities -> {df['intermediate_code'].nunique()} intermediate regions", flush=True)
    return muni_to_intermediate, state_to_intermediates


def process_srag_csv(filepath, muni_to_intermediate):
    """Process a single SRAG CSV file (2010-2018 format)."""
    year = filepath.stem.replace('srag_', '')
    print(f"  Processing CSV: {filepath.name} (year {year})...", flush=True)
    
    # Read with semicolon separator, latin-1 encoding
    try:
        df = pd.read_csv(filepath, sep=';', encoding='latin-1', 
                         usecols=lambda c: c in ['NU_IDADE_N', 'DT_SIN_PRI', 'ID_MN_RESI', 'DT_NOTIFIC'],
                         low_memory=False)
    except Exception as e:
        print(f"    ERROR reading {filepath.name}: {e}", flush=True)
        return pd.DataFrame()
    
    initial_rows = len(df)
    
    # Decode age and filter elderly (60+)
    df['age_years'] = df['NU_IDADE_N'].apply(decode_age_csv)
    df = df[df['age_years'] >= 60.0].copy()
    
    # Parse date (use symptom onset date, fall back to notification date)
    df['date'] = df['DT_SIN_PRI'].apply(parse_date_flexible)
    mask_no_date = df['date'].isna()
    if mask_no_date.any() and 'DT_NOTIFIC' in df.columns:
        df.loc[mask_no_date, 'date'] = df.loc[mask_no_date, 'DT_NOTIFIC'].apply(parse_date_flexible)
    
    df = df.dropna(subset=['date'])
    
    # Map municipality to intermediate region
    df['ID_MN_RESI'] = pd.to_numeric(df['ID_MN_RESI'], errors='coerce')
    df = df.dropna(subset=['ID_MN_RESI'])
    df['muni_code_6'] = df['ID_MN_RESI'].astype(int)
    df['intermediate_code'] = df['muni_code_6'].map(muni_to_intermediate)
    
    mapped = df['intermediate_code'].notna().sum()
    unmapped = df['intermediate_code'].isna().sum()
    df = df.dropna(subset=['intermediate_code'])
    df['intermediate_code'] = df['intermediate_code'].astype(int)
    
    elderly_count = len(df)
    print(f"    {initial_rows} total -> {elderly_count} elderly 60+ (mapped: {mapped}, unmapped: {unmapped})", flush=True)
    
    return df[['date', 'intermediate_code']].copy()


def process_srag_parquet(filepath, muni_to_intermediate):
    """Process a single SRAG Parquet file (2019-2024 format).
    
    Key differences from CSV format:
    - TP_IDADE: 1=days, 2=months, 3=years (CSV uses 4=years in encoded NU_IDADE_N)
    - CO_MUN_RES: 6-digit IBGE code (string), replaces numeric ID_MN_RESI
    - ID_MN_RESI: Contains city NAMES (string), not codes
    """
    year = filepath.stem.replace('srag_', '')
    print(f"  Processing Parquet: {filepath.name} (year {year})...", flush=True)
    
    # Read only needed columns — use CO_MUN_RES for municipality code
    needed_cols = ['NU_IDADE_N', 'TP_IDADE', 'DT_SIN_PRI', 'CO_MUN_RES', 'DT_NOTIFIC']
    
    try:
        schema = pq.read_schema(filepath)
        available_cols = [f.name for f in schema]
        cols_to_read = [c for c in needed_cols if c in available_cols]
        
        table = pq.read_table(filepath, columns=cols_to_read)
        df = table.to_pandas()
    except Exception as e:
        print(f"    ERROR reading {filepath.name}: {e}", flush=True)
        return pd.DataFrame()
    
    initial_rows = len(df)
    
    # Decode age with TP_IDADE (3=years in parquet format)
    if 'TP_IDADE' in df.columns:
        df['age_years'] = df.apply(lambda r: decode_age_parquet(r.get('TP_IDADE'), r.get('NU_IDADE_N')), axis=1)
    else:
        # Fallback to CSV-style encoding
        df['age_years'] = df['NU_IDADE_N'].apply(decode_age_csv)
    
    df = df[df['age_years'] >= 60.0].copy()
    
    # Parse date
    df['date'] = pd.to_datetime(df['DT_SIN_PRI'], errors='coerce', dayfirst=True)
    mask_no_date = df['date'].isna()
    if mask_no_date.any() and 'DT_NOTIFIC' in df.columns:
        df.loc[mask_no_date, 'date'] = pd.to_datetime(df.loc[mask_no_date, 'DT_NOTIFIC'], errors='coerce', dayfirst=True)
    
    df = df.dropna(subset=['date'])
    
    # Map municipality to intermediate region using CO_MUN_RES (6-digit IBGE code as string)
    if 'CO_MUN_RES' in df.columns:
        df['muni_code_6'] = pd.to_numeric(df['CO_MUN_RES'], errors='coerce')
    else:
        # Fallback to ID_MN_RESI if somehow numeric
        df['muni_code_6'] = pd.to_numeric(df.get('ID_MN_RESI'), errors='coerce')
    
    df = df.dropna(subset=['muni_code_6'])
    df['muni_code_6'] = df['muni_code_6'].astype(int)
    df['intermediate_code'] = df['muni_code_6'].map(muni_to_intermediate)
    
    mapped = df['intermediate_code'].notna().sum()
    unmapped = df['intermediate_code'].isna().sum()
    df = df.dropna(subset=['intermediate_code'])
    df['intermediate_code'] = df['intermediate_code'].astype(int)
    
    elderly_count = len(df)
    print(f"    {initial_rows} total -> {elderly_count} elderly 60+ (mapped: {mapped}, unmapped: {unmapped})", flush=True)
    
    return df[['date', 'intermediate_code']].copy()


def process_all_srag(muni_to_intermediate):
    """Process all SRAG files and aggregate to daily by intermediate region."""
    print("\n" + "="*60, flush=True)
    print("PROCESSING SRAG (INFLUENZA) DATA", flush=True)
    print("="*60, flush=True)
    
    all_records = []
    
    # Process CSV files (2010-2018)
    for year in range(2010, 2019):
        csv_file = TEMP_SRAG_DIR / f'srag_{year}.csv'
        if csv_file.exists():
            records = process_srag_csv(csv_file, muni_to_intermediate)
            if len(records) > 0:
                all_records.append(records)
    
    # Process Parquet files (2019-2024)
    for year in range(2019, 2025):
        pq_file = TEMP_SRAG_DIR / f'srag_{year}.parquet'
        if pq_file.exists():
            records = process_srag_parquet(pq_file, muni_to_intermediate)
            if len(records) > 0:
                all_records.append(records)
    
    if not all_records:
        print("ERROR: No SRAG data processed!", flush=True)
        return None
    
    # Combine all records
    combined = pd.concat(all_records, ignore_index=True)
    combined['date'] = pd.to_datetime(combined['date']).dt.date
    
    print(f"\nTotal elderly SRAG records: {len(combined):,}", flush=True)
    print(f"Date range: {combined['date'].min()} to {combined['date'].max()}", flush=True)
    print(f"Intermediate regions: {combined['intermediate_code'].nunique()}", flush=True)
    
    # Aggregate: daily counts by intermediate region
    daily = combined.groupby(['intermediate_code', 'date']).size().reset_index(name='srag_cases')
    daily['date'] = pd.to_datetime(daily['date'])
    daily = daily.sort_values(['intermediate_code', 'date']).reset_index(drop=True)
    
    print(f"\nAggregated to {len(daily):,} region-day observations", flush=True)
    print(f"  Mean daily cases per region: {daily['srag_cases'].mean():.2f}", flush=True)
    print(f"  Max daily cases: {daily['srag_cases'].max()}", flush=True)
    
    # Save
    output_file = RESULTS_DIR / 'influenza_daily_by_intermediate_region.parquet'
    daily.to_parquet(output_file, index=False)
    print(f"\nSaved to: {output_file}", flush=True)
    print(f"  File size: {output_file.stat().st_size / 1024:.0f} KB", flush=True)
    
    return daily


def process_cams(state_to_intermediates):
    """Map CAMS state-level pollution to intermediate regions."""
    print("\n" + "="*60, flush=True)
    print("PROCESSING CAMS (POLLUTION) DATA", flush=True)
    print("="*60, flush=True)
    
    cams_file = RESULTS_DIR / 'cams_pollution_state_daily.csv'
    if not cams_file.exists():
        print(f"ERROR: CAMS file not found: {cams_file}", flush=True)
        return None
    
    cams = pd.read_csv(cams_file)
    print(f"Loaded CAMS data: {len(cams):,} rows", flush=True)
    print(f"  Date range: {cams['date'].min()} to {cams['date'].max()}", flush=True)
    print(f"  States: {cams['state_abbrev'].nunique()}", flush=True)
    
    # Rename columns to match R script expectations
    cams = cams.rename(columns={
        'pm25_mean_ugm3': 'pm25',
        'pm10_mean_ugm3': 'pm10',
        'o3_column_mean_kgm2': 'o3'
    })
    
    # Create state -> list of intermediate codes lookup
    # Each intermediate region inherits its parent state's pollution values
    rows = []
    for state, intermediates in state_to_intermediates.items():
        state_data = cams[cams['state_abbrev'] == state][['date', 'pm25', 'pm10', 'o3']].copy()
        
        if len(state_data) == 0:
            continue
        
        for int_code in intermediates:
            region_data = state_data.copy()
            region_data['intermediate_code'] = int(int_code)
            rows.append(region_data)
    
    if not rows:
        print("ERROR: No CAMS data mapped!", flush=True)
        return None
    
    result = pd.concat(rows, ignore_index=True)
    result['date'] = pd.to_datetime(result['date'])
    result = result.sort_values(['intermediate_code', 'date']).reset_index(drop=True)
    
    print(f"\nMapped to intermediate regions:", flush=True)
    print(f"  {result['intermediate_code'].nunique()} intermediate regions", flush=True)
    print(f"  {len(result):,} region-day observations", flush=True)
    print(f"  Date range: {result['date'].min().date()} to {result['date'].max().date()}", flush=True)
    
    # Save
    output_file = RESULTS_DIR / 'cams_intermediate_daily.parquet'
    result[['intermediate_code', 'date', 'pm25', 'pm10', 'o3']].to_parquet(output_file, index=False)
    print(f"\nSaved to: {output_file}", flush=True)
    print(f"  File size: {output_file.stat().st_size / 1024:.0f} KB", flush=True)
    
    return result


def main():
    print("="*60, flush=True)
    print("SRAG + CAMS DATA PROCESSING PIPELINE", flush=True)
    print(f"Started: {datetime.now()}", flush=True)
    print("="*60, flush=True)
    
    # Load mapping
    muni_to_intermediate, state_to_intermediates = load_municipality_mapping()
    
    # Process SRAG
    flu_result = process_all_srag(muni_to_intermediate)
    
    # Process CAMS
    cams_result = process_cams(state_to_intermediates)
    
    # Summary
    print("\n" + "="*60, flush=True)
    print("PROCESSING COMPLETE", flush=True)
    print("="*60, flush=True)
    
    if flu_result is not None:
        print(f"  Influenza: {len(flu_result):,} region-days, {flu_result['intermediate_code'].nunique()} regions", flush=True)
    else:
        print("  Influenza: FAILED", flush=True)
    
    if cams_result is not None:
        print(f"  Pollution: {len(cams_result):,} region-days, {cams_result['intermediate_code'].nunique()} regions", flush=True)
    else:
        print("  Pollution: FAILED", flush=True)
    
    print(f"\nFinished: {datetime.now()}", flush=True)


if __name__ == '__main__':
    main()
