import GEOparse
from .io import write_json

def run(args, ctx, logger):
    gse = GEOparse.get_GEO(args.gse, destdir=ctx.step_dir(1), how="full")
    gpl = GEOparse.get_GEO(args.platform, destdir=ctx.step_dir(1))
    gpl.table.to_csv(ctx.step_dir(1)/"GPL570.txt", sep="\t", index=False)

    write_json(ctx.reports_dir/"geo_summary.json", {
        "gse": args.gse,
        "platform": args.platform,
        "n_samples": len(gse.gsms)
    })
