"""
Create mortality parquet for ages 18-59 (working-age adults).
Reuses parsing logic from 00_unified_mortality_processor.py.
Produces: mortality_intermediate_daily_18_59.parquet
"""

import pandas as pd
import numpy as np
from pathlib import Path
from typing import Optional

# =============================================================================
# PATHS
# =============================================================================
SCRIPT_DIR = Path(__file__).resolve().parent
INPUT_DIR = SCRIPT_DIR.parent.parent.parent / 'Input_data'
OUTPUT_DIR = SCRIPT_DIR.parent / 'results'
MAPPING_FILE = OUTPUT_DIR / 'municipality_to_all_regions_map.csv'

YEARS = range(2010, 2025)
AGE_MIN = 18
AGE_MAX = 60  # exclusive (18-59)

# =============================================================================
# PARSING FUNCTIONS (from unified processor)
# =============================================================================

def detect_csv_format(file_path: Path) -> dict:
    with open(file_path, 'r', encoding='latin1') as f:
        header_line = f.readline()
        first_data_line = f.readline()

    comma_count = header_line.count(',')
    semicolon_count = header_line.count(';')
    sep = ';' if semicolon_count > comma_count else ','

    try:
        date_sample = first_data_line.split(sep)[header_line.split(sep).index('DTOBITO')].strip().replace('"', '')
        date_format = 'iso' if '-' in date_sample else 'dmy'
    except:
        date_format = 'dmy'

    try:
        sexo_idx = [c.strip().strip('"') for c in header_line.split(sep)].index('SEXO')
        sexo_sample = first_data_line.split(sep)[sexo_idx].strip().strip('"')
        sexo_format = 'text' if sexo_sample.lower() in ['masculino', 'feminino'] else 'numeric'
    except:
        sexo_format = 'numeric'

    return {'separator': sep, 'date_format': date_format, 'sexo_format': sexo_format}


def parse_age(idade_str) -> Optional[int]:
    try:
        s = str(idade_str).strip().replace(',', '').replace('"', '')
        if s in ('', 'nan', 'None', 'NA'):
            return None
        idade = int(float(s))
        if idade >= 500:
            return idade - 400
        elif idade >= 400:
            return idade - 400
        elif idade >= 300:
            return 0
        elif idade >= 200:
            return 0
        elif idade >= 100:
            return 0
        else:
            return 0
    except (ValueError, TypeError):
        return None


def parse_date(dtobito_str, date_format: str) -> Optional[pd.Timestamp]:
    try:
        s = str(dtobito_str).strip().replace('"', '')
        if date_format == 'iso' or '-' in s:
            return pd.Timestamp(s)
        else:
            if len(s) == 8:
                return pd.Timestamp(day=int(s[:2]), month=int(s[2:4]), year=int(s[4:8]))
        return None
    except:
        return None


# =============================================================================
# LOAD MAPPING
# =============================================================================
print("Loading municipality mapping...")
mapping = pd.read_csv(MAPPING_FILE)

# Create 6-digit and 7-digit lookups
muni_to_intermediate = dict(zip(mapping['code_muni'].astype(str).str[:6].astype(int), mapping['intermediate_code']))
muni_to_intermediate_7 = dict(zip(mapping['code_muni'].astype(int), mapping['intermediate_code']))

# =============================================================================
# PROCESS FILES
# =============================================================================
print(f"\nProcessing mortality for ages {AGE_MIN}-{AGE_MAX-1}...")
all_records = []

for year in YEARS:
    yy = str(year)[-2:]
    file_path = INPUT_DIR / f'DO{yy}OPEN.csv'
    if not file_path.exists():
        print(f"  [{year}] File not found: {file_path.name}")
        continue

    print(f"  [{year}] Processing {file_path.name}...", end=' ')
    fmt = detect_csv_format(file_path)

    try:
        df = pd.read_csv(
            file_path, sep=fmt['separator'], encoding='latin1',
            usecols=['DTOBITO', 'CODMUNRES', 'IDADE'],
            dtype=str, low_memory=False
        )
        df.columns = df.columns.str.strip().str.strip('"')

        df['date'] = df['DTOBITO'].apply(lambda x: parse_date(x, fmt['date_format']))
        df['age'] = df['IDADE'].apply(parse_age)
        df['muni_code'] = pd.to_numeric(
            df['CODMUNRES'].astype(str).str.replace('"', '').str[:6], errors='coerce'
        )

        # Drop invalid
        df = df.dropna(subset=['date', 'muni_code', 'age'])
        df['muni_code'] = df['muni_code'].astype(int)
        df = df[df['muni_code'] < 999990]

        # Filter to 18-59
        df = df[(df['age'] >= AGE_MIN) & (df['age'] < AGE_MAX)]

        # Map to intermediate region
        df['intermediate_code'] = df['muni_code'].map(muni_to_intermediate)
        missing = df['intermediate_code'].isna()
        if missing.sum() > 0:
            df.loc[missing, 'intermediate_code'] = df.loc[missing, 'muni_code'].map(
                lambda x: muni_to_intermediate_7.get(int(str(x) + '0'), np.nan)
            )

        df = df.dropna(subset=['intermediate_code'])
        df['intermediate_code'] = df['intermediate_code'].astype(int)

        records = df[['date', 'intermediate_code']].copy()
        all_records.append(records)
        print(f"{len(records):,} deaths (age {AGE_MIN}-{AGE_MAX-1})")

    except Exception as e:
        print(f"ERROR: {e}")

# =============================================================================
# AGGREGATE AND SAVE
# =============================================================================
print("\nAggregating...")
df_all = pd.concat(all_records, ignore_index=True)
df_all['date'] = pd.to_datetime(df_all['date']).dt.date.astype(str)

df_agg = (df_all
    .groupby(['date', 'intermediate_code'])
    .size()
    .reset_index(name='deaths_18_59')
    .sort_values(['intermediate_code', 'date'])
    .reset_index(drop=True)
)

# Rename for consistency with R script expectations
df_agg = df_agg.rename(columns={'intermediate_code': 'region_code'})

output_path = OUTPUT_DIR / 'mortality_intermediate_daily_18_59.parquet'
df_agg.to_parquet(output_path, index=False)

total = df_agg['deaths_18_59'].sum()
n_regions = df_agg['region_code'].nunique()
print(f"\nSaved: {output_path.name}")
print(f"  Total deaths: {total:,}")
print(f"  Regions: {n_regions}")
print(f"  Date range: {df_agg['date'].min()} to {df_agg['date'].max()}")
print("Done!")
