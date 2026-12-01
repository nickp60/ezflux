#!/usr/bin/env python3
"""Metabolic Exchange Score (MES) of every sample in one GrowthResults zip.

MES is micom's cross-feeding score (micom.interaction.MES): for one metabolite in one sample, the harmonic mean of the number of
taxa that export it (producers) and the number that import it (consumers), 2pc / (p + c). It is zero without cross-feeding of the
metabolite and high when many taxa both produce and consume it. Only fluxes larger than --cutoff count (default: the tolerance the
growth simulation used), and the medium is not a taxon. Marcelino et al., Nat Commun 14, 6546 (2023).

Writes one row per sample and metabolite with fluxes above the cutoff: metabolite, name, sample_id, MES (micom also has more
annotations per metabolite, they are in the results zip). A zip without such fluxes gives a table with the header only.
"""
import argparse
import sys

import pandas as pd
from micom.batch.results import load_results
from micom.interaction import MES

COLUMNS = ["metabolite", "name", "sample_id", "MES"]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--zip", required=True, help="GrowthResults zip (one or more samples)")
    p.add_argument("--out", required=True, help="output CSV")
    p.add_argument("--cutoff", type=float, help="smallest flux that counts (default: the tolerance stored in the results)")
    args = p.parse_args()

    results = load_results(args.zip)
    exchanges = results.exchanges
    cutoff = args.cutoff if args.cutoff is not None else exchanges.tolerance.iloc[0]
    counted = exchanges[(exchanges.flux.abs() > cutoff) & (exchanges.taxon != "medium")]
    if counted.empty:   # micom's MES fails on an empty selection
        print(f"WARNING: no exchange flux above {cutoff} in {args.zip}: the MES table is empty", file=sys.stderr)
        pd.DataFrame(columns=COLUMNS).to_csv(args.out, index=False)
        return
    mes = MES(results, cutoff).sort_values(["sample_id", "metabolite"])[COLUMNS]
    mes.to_csv(args.out, index=False)
    print(f"MES of {mes.sample_id.nunique()} samples, {len(mes)} sample-metabolite pairs (cutoff {cutoff})")


if __name__ == "__main__":
    main()
