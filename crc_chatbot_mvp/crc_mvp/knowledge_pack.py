from dataclasses import dataclass
from pathlib import Path
import pandas as pd

@dataclass
class KnowledgePack:
    gene_catalog: pd.DataFrame
    promoter_index: pd.DataFrame
    pack_dir: Path

def load_knowledge_pack(pack_dir: Path) -> KnowledgePack:
    pack_dir = Path(pack_dir)
    gc = pd.read_csv(pack_dir / "crc_gene_catalog.tsv", sep="\t")
    pi = pd.read_csv(pack_dir / "promoter_index.tsv", sep="\t")
    return KnowledgePack(gc, pi, pack_dir)
