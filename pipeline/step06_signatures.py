import pandas as pd
from .constants import SUBTYPES
from .io import save_tsv, write_json

def run(args, ctx, logger):
    rows = []
    genes = set()

    for s in SUBTYPES:
        f = ctx.step_dir(6)/f"DE_{s}.tsv.gz"
        if not f.exists(): continue
        de = pd.read_csv(f, sep="\t")
        up = de.sort_values("logFC", ascending=False).head(args.n_up)
        down = de.sort_values("logFC").head(args.n_down)

        for _, r in pd.concat([up, down]).iterrows():
            rows.append({"subtype": s, "gene": r.gene})
            genes.add(r.gene)

    save_tsv(pd.DataFrame(rows), ctx.step_dir(7)/"signature_genes.tsv")
    save_tsv(pd.DataFrame({"gene": list(genes)}), ctx.step_dir(7)/"signature_union.tsv")
    write_json(ctx.step_dir(7)/"signature_summary.json", {"n_genes": len(genes)})
