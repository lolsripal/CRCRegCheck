from pathlib import Path

def ensure_dir(p):
    Path(p).mkdir(parents=True, exist_ok=True)

def load_fasta_by_id(ref_seq_id, knowledge_pack_dir):
    fasta_dir = Path(knowledge_pack_dir) / "promoter_fastas"
    fasta_path = fasta_dir / f"{ref_seq_id}.fa"

    if not fasta_path.exists():
        raise FileNotFoundError(f"FASTA not found for ref_seq_id: {ref_seq_id}")

    lines = [
        l.strip()
        for l in fasta_path.read_text().splitlines()
        if l.strip() and not l.startswith(">")
    ]
    return "".join(lines)