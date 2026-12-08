from pathlib import Path
import argparse
import numpy as np
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument('--input', default='example.csv')
parser.add_argument('--outdir', default='results')
args = parser.parse_args()
out = Path(args.outdir); out.mkdir(parents=True, exist_ok=True)
d = pd.read_csv(args.input)
assert d.genome_id.is_unique
keep = d.isolation_source.notna() & d.isolation_source.str.strip().ne('') & d.Contigs.le(300) & d.N50.gt(50000) & d.completeness.gt(90) & d.contamination.lt(5)
d.assign(retained=keep).to_csv(out/'quality_audit.csv', index=False)
d.loc[keep].to_csv(out/'filtered_assemblies.csv', index=False)
