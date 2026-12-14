"""Step 6: candidate gene set.

Per CMS subtype, genes significant after BH correction (q < fdr) are classified as
up- or down-regulated; the n_up / n_down strongest of each (by logFC) are kept.
Subtype lists are merged into a single candidate gene set.
"""

import pandas as pd

from .constants import SUBTYPES
from .io import save_tsv, write_json


def select_signature(de, n_up, n_down, fdr=0.05):
    sig = de[de["qval"] < fdr]
    up = sig[sig["logFC"] > 0].sort_values("logFC", ascending=False).head(n_up)
    down = sig[sig["logFC"] < 0].sort_values("logFC").head(n_down)
    return up, down


def run(args, ctx, logger):
    fdr = getattr(args, "fdr", 0.05)
    rows, genes = [], set()
    for s in SUBTYPES:
        f = ctx.step_dir(6) / f"DE_{s}.tsv.gz"
        if not f.exists():
            continue
        up, down = select_signature(pd.read_csv(f, sep="\t"), args.n_up, args.n_down, fdr)
        for direction, block in (("up", up), ("down", down)):
            for g in block["gene"]:
                rows.append({"subtype": s, "gene": g, "direction": direction})
                genes.add(g)

    save_tsv(pd.DataFrame(rows), ctx.step_dir(7) / "signature_genes.tsv")
    save_tsv(pd.DataFrame({"gene": sorted(genes)}), ctx.step_dir(7) / "signature_union.tsv")
    write_json(ctx.step_dir(7) / "signature_summary.json", {"n_genes": len(genes), "fdr": fdr})
