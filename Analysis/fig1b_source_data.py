"""Citations per year behind Figure 1B.

Reads the stored PubMed results (per_tool_years.json, written by PubMedFigure.ipynb) and counts the
citing papers per tool and year.

Usage:   python fig1b_source_data.py
Output:  figure1_data/Fig1B_citations.csv
"""

import json
from pathlib import Path
import pandas as pd

years = json.loads(Path('per_tool_years.json').read_text())
tools = ['Seurat (any)', 'Scanpy', 'SoupX', 'DecontX', 'CellBender', 'Others']
d = (
    pd.DataFrame({t: pd.Series(years[t]).value_counts() for t in tools})
    .reindex(range(2015, 2026))
    .fillna(0)
    .astype(int)
    .rename_axis('Year')
)
d['Ambient tools (% of Seurat + Scanpy)'] = (
    100 * d[tools[2:]].sum(axis=1) / d[tools[:2]].sum(axis=1)
).round(1)
d = d.rename(columns={'Seurat (any)': 'Seurat (v1-5)', 'Others': 'Others (FastCAR, scCDC)'})
Path('figure1_data').mkdir(exist_ok=True)
d.reset_index().to_csv('figure1_data/Fig1B_citations.csv', index=False)
print(d.to_string())
