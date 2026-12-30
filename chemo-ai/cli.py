#!/usr/bin/env python3
import csv
import json
import subprocess
import tempfile
from pathlib import Path
import typer
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")
app = typer.Typer(help="Chemo AI: molecular solubility (logS) prediction CLI")
DEFAULT_CKPT = "/app/ckpt/model_0/best.pt"


def predict_values(smiles_list, ckpt):
    with tempfile.TemporaryDirectory() as d:
        q = Path(d) / "q.csv"
        p = Path(d) / "p.csv"
        with q.open("w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["smiles"])
            for s in smiles_list:
                w.writerow([s])
        cmd = ["chemprop", "predict", "--test-path", str(q),
               "--model-paths", ckpt, "--preds-path", str(p)]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError(r.stderr[-2000:])
        with p.open(encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        col = "logS" if "logS" in rows[0] else list(rows[0].keys())[-1]
        return [float(r[col]) for r in rows]


@app.command()
def predict(smiles: str, ckpt: str = DEFAULT_CKPT, out: str = None):
    """Predict water solubility (logS) for one SMILES."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise typer.BadParameter(f"Invalid SMILES: {smiles}")
    canonical = Chem.MolToSmiles(mol)
    val = predict_values([canonical], ckpt)[0]
    res = {
        "smiles": smiles,
        "logS_pred": round(val, 3),
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "mw": round(Descriptors.MolWt(mol), 2),
    }
    text = json.dumps(res, ensure_ascii=False, indent=2)
    if out:
        Path(out).write_text(text, encoding="utf-8")
    print(text)


@app.command()
def batch(input_csv: str, out: str = "preds.csv", ckpt: str = DEFAULT_CKPT):
    """Batch predict for a CSV containing a 'smiles' column."""
    with Path(input_csv).open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    smis = []
    for r in rows:
        m = Chem.MolFromSmiles(r["smiles"])
        if m is None:
            raise typer.BadParameter(f"Invalid SMILES: {r['smiles']}")
        smis.append(Chem.MolToSmiles(m))
    vals = predict_values(smis, ckpt)
    with Path(out).open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["smiles", "logS_pred", "formula", "mw"])
        for s, v in zip(smis, vals):
            m = Chem.MolFromSmiles(s)
            w.writerow([s, round(v, 3), rdMolDescriptors.CalcMolFormula(m),
                        round(Descriptors.MolWt(m), 2)])
    typer.echo(f"Wrote {len(vals)} predictions to {out}")


if __name__ == "__main__":
    app()
