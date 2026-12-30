# chemo-suite - Offline Chemistry AI for the Terminal

A YOLO-style command-line experience for chemistry: three self-contained Docker images that run entirely offline on a Linux x86_64 machine, with no GPU and no internet connection required after installation.

| Tool | What it does | Input | Output |
|---|---|---|---|
| `chemo-ai` | Predicts aqueous solubility (LogS) | One SMILES string | `logS_pred`, `formula`, `mw` |
| `chemo-rxn` | Decides whether two species form a bond or undergo a reaction | Molecular formulas | Bond order / bond energy, or balanced equation, dH / dG, reaction type and conditions |
| `chemo-bind` | Estimates whether an unfamiliar molecule pair binds, and how | Two molecules | Binding type, probability, key features, rule evidence, applicability domain |

Target platform: **Linux x86_64 + Docker Engine**. WSL is not required. Verified with `--network none`.

> **Release images vs. source language**: the pre-built v1.0.0 tarballs distributed as Release assets were built from the original Chinese-labelled sources. All source code and documentation in this repository are in English. Rebuild from the included Dockerfiles (Section 6) to get English output.

---

## 1. Repository contents

```
chemo-suite/
├── README.md                     # this file
├── LICENSE                       # MIT
├── .gitignore
├── chemo-ai/                     # solubility prediction (Chemprop D-MPNN)
│   ├── cli.py
│   ├── Dockerfile
│   └── requirements.txt
├── chemo-rxn/                    # bonding & reaction analysis (rules + thermodynamic tables)
│   ├── cli.py                    # Python standard library only
│   └── Dockerfile
├── chemo-bind/                   # molecule-pair binding classifier (hand-written random forest)
│   ├── cli.py                    # Python standard library only
│   └── Dockerfile
└── docs/
    ├── STUDENT_GUIDE.md          # quick guide for recipients
    └── FULL_GUIDE.md             # complete reference (setup, commands, maintenance)
```

**Do not commit** (already covered by `.gitignore`):

- The three exported images `chemo-ai_v1.0.0.tar.gz` (706 MB), `chemo-rxn_v1.0.0.tar.gz` (188 MB), `chemo-bind_v1.0.0.tar.gz` (188 MB), 1.1 GB total. Git rejects files above 100 MiB; distribute them as **GitHub Release assets** (limit 2 GiB per asset).
- The trained weights `ckpt/model_0/best.pt` - packaged inside the image, or obtainable from a Release.
- `.venv`, virtual machine `.vmdk` files, caches, logs, and any script containing credentials or local paths.

---

## 2. Quick start (Linux x86_64)

### 2.1 Install Docker Engine

```bash
uname -m                                # must print x86_64
sudo apt-get update
sudo apt-get install -y ca-certificates curl gnupg
sudo install -m 0755 -d /etc/apt/keyrings
curl -fsSL https://download.docker.com/linux/ubuntu/gpg | sudo gpg --dearmor -o /etc/apt/keyrings/docker.gpg
sudo chmod a+r /etc/apt/keyrings/docker.gpg
echo "deb [arch=$(dpkg --print-architecture) signed-by=/etc/apt/keyrings/docker.gpg] \
  https://download.docker.com/linux/ubuntu $(. /etc/os-release && echo "$VERSION_CODENAME") stable" \
  | sudo tee /etc/apt/sources.list.d/docker.list > /dev/null
sudo apt-get update
sudo apt-get install -y docker-ce docker-ce-cli containerd.io docker-buildx-plugin
sudo usermod -aG docker $USER && newgrp docker
docker run --rm hello-world
```

If `download.docker.com` times out, switch to the Aliyun mirror:

```bash
echo "deb [arch=$(dpkg --print-architecture) signed-by=/etc/apt/keyrings/docker.gpg] \
  https://mirrors.aliyun.com/docker-ce/linux/ubuntu $(. /etc/os-release && echo "$VERSION_CODENAME") stable" \
  | sudo tee /etc/apt/sources.list.d/docker.list > /dev/null
sudo apt-get update && sudo apt-get install -y docker-ce docker-ce-cli containerd.io
```

### 2.2 Import the images

Place the three `.tar.gz` files and their `.sha256` files in one directory, then:

```bash
cd ~/chemo
sha256sum -c chemo-ai_v1.0.0.sha256
sha256sum -c chemo-rxn_v1.0.0.sha256
sha256sum -c chemo-bind_v1.0.0.sha256
docker load -i chemo-ai_v1.0.0.tar.gz
docker load -i chemo-rxn_v1.0.0.tar.gz
docker load -i chemo-bind_v1.0.0.tar.gz
docker images | grep chemo
```

SHA256 of the published images (exported with `gzip -n` so re-exports are reproducible):

| Image | SHA256 |
|---|---|
| `chemo-ai_v1.0.0.tar.gz` | `64720c6d508eaf3c4745cc9d9b0a5aaf9e078159f978b0600c95e1f8787f667e` |
| `chemo-rxn_v1.0.0.tar.gz` | `94389c33fa3fda6254f76677f45dd2af52ce5c60329ebaca1c8f2d8a946ff3ef` |
| `chemo-bind_v1.0.0.tar.gz` | `684de536f81ab15ba683aa882731bd5d04f7ed4b75c7cd9ff2ff428b467343b7` |

### 2.3 Set up short commands (optional, recommended)

```bash
cat >> ~/.bashrc <<'EOF'
alias chemo='docker run --rm -v "$PWD:/data" chemo-ai:v1.0.0'
alias chemo-rxn='docker run --rm chemo-rxn:v1.0.0'
alias chemo-bind='docker run --rm chemo-bind:v1.0.0'
EOF
source ~/.bashrc
```

---

## 3. Commands

### 3.1 `chemo-ai` - solubility prediction

```bash
chemo predict "CCO"
# {"smiles": "CCO", "logS_pred": 0.064, "formula": "C2H6O", "mw": 46.07}

chemo predict "c1ccccc1" --out result.json
```

For batch prediction, create `query.csv` in the current directory; the first column must be named `smiles`:

```csv
smiles
CCO
c1ccccc1
```

```bash
chemo batch query.csv --out preds.csv
```

An invalid SMILES produces an error with exit code 2. `logS_pred` is an estimate in log(mol/L); larger means more soluble.

### 3.2 `chemo-rxn` - bonding and reaction analysis

```bash
chemo-rxn bond C O
# can_bind: true, product CO, bond order 3, length 112.8 pm, dissociation energy 1072 kJ/mol

chemo-rxn react CO H2O
# CO + H2O <=> CO2 + H2, Water-gas shift reaction (Redox reaction)
# dH = -41.15 kJ/mol, dG = -28.62 kJ/mol, plus oxidation-state changes and catalyst conditions

chemo-rxn react CO H2O --T 500     # temperature correction: dG(500 K) = -20.13 kJ/mol, K ~ 127
chemo-rxn bond CO H2O              # weak non-covalent interaction, no new covalent bond
chemo-rxn table                    # list built-in species and rules
```

### 3.3 `chemo-bind` - molecule-pair binding classifier

```bash
chemo-bind predict C O            # can_bind: true, ["covalent_bond"], probability 0.914
chemo-bind predict He He          # can_bind: false (closed shell, bond order 0)
chemo-bind predict CO H2O         # ["chemical_reaction", "noncovalent_binding"], with rule evidence
chemo-bind predict C2H6 O2        # pair outside the rule table; prints tendency and applicability domain
chemo-bind explain                # feature-importance patterns of binding vs. non-binding pairs
```

`applicability_domain: out_of_domain` means the pair lies outside the training feature range, so confidence is low and independent verification is needed.

---

## 4. Data and methods

| Tool | Approach | Key results |
|---|---|---|
| `chemo-ai` | ESOL cleaned to 1117 valid deduplicated molecules; Murcko scaffold split 893/111/113; Chemprop v2 D-MPNN trained with best validation checkpoint | Test RMSE **0.946**, MAE 0.668, R2 0.765; ECFP4 + random forest baseline RMSE 1.761, R2 0.211 (46.3% RMSE reduction) |
| `chemo-rxn` | NIST/JANAF/CRC thermodynamics for 38 species, 9 diatomic bond parameter sets, 4 non-covalent complexes, 28 element-balanced reaction rules | Values traceable to reference tables; unknown species return an explicit error with exit code 2 |
| `chemo-bind` | 630 molecule pairs generated from 35 atoms/molecules (53 positive / 577 negative), 14 formula-derived features, 3 hand-written Python random forests (40 trees each) plus a closed-shell valence constraint | Balanced test accuracy: covalent 0.971, reaction 0.698, non-covalent 0.913 |

The last two tools use only the Python standard library; the CART decision tree and random forest are implemented from scratch without scikit-learn.

---

## 5. Limitations and known issues

1. **Estimates are not experimental values**: `chemo-ai` LogS error is about +/-0.95 log units.
2. **Thermodynamically feasible does not mean fast**: dG < 0 in `chemo-rxn` says nothing about kinetics. `CO + H2O` is extremely slow at room temperature without a catalyst; industry uses 180-450 C with catalysts.
3. **No guesses outside the handbook**: `chemo-rxn` covers only 38 species and 28 rules, and returns an explicit error for anything else.
4. **`chemo-bind` is a teaching-grade demo**: labels are generated from rules and thermodynamic data, so the model cannot exceed those rules. Positive samples are scarce (only 4 for non-covalent binding) and reaction-class balanced accuracy is 0.698.
5. **Known misclassifications**: `chemo-bind predict Fe O2` incorrectly reports no binding and still labels the pair `in_domain`; `chemo-bind predict C6H12O6 O2` is also wrong but correctly flagged `out_of_domain`. **Do not use it for reliable predictions on genuinely unfamiliar molecules**; verify with xTB/DFT or experiment.
6. **Pairwise input is mandatory**: a single molecule cannot be judged "bindable" without specifying its partner.

---

## 6. Building images from source

`chemo-rxn` and `chemo-bind` need nothing beyond Python 3.12 from Ubuntu 24.04:

```bash
cd chemo-rxn && docker build -t chemo-rxn:v1.0.0 .
cd ../chemo-bind && docker build -t chemo-bind:v1.0.0 .
```

`chemo-ai` requires trained weights:

```bash
cd chemo-ai
mkdir -p ckpt/model_0
# place best.pt at ckpt/model_0/best.pt, or download it from a GitHub Release
docker build -t chemo-ai:v1.0.0 .
```

Export a distributable offline package (`-n` removes the gzip timestamp so checksums stay stable):

```bash
docker save chemo-ai:v1.0.0 | gzip -n > chemo-ai_v1.0.0.tar.gz
sha256sum chemo-ai_v1.0.0.tar.gz > chemo-ai_v1.0.0.sha256
```

For networks with restricted access, replace the pip index in the Dockerfile with `https://pypi.tuna.tsinghua.edu.cn/simple` and the PyTorch CPU wheel source with `https://ftp.sjtu.edu.cn/pytorch-wheels/cpu`. The original offline build used a `debootstrap`-generated `ubuntu-local:24.04` base image to bypass Docker Hub rate limits; this repository ships reproducible public builds on `python:3.12-slim` / `ubuntu:24.04` with identical dependencies and entry points.

---

## 7. Troubleshooting

| Symptom | Cause and fix |
|---|---|
| `docker: command not found` | Docker not installed, or `newgrp docker` was not run |
| `permission denied while trying to connect to the Docker daemon` | Run `sudo usermod -aG docker $USER && newgrp docker` |
| `sha256sum: ... FAILED` | Transfer corruption; copy the file again |
| `preds.csv` not found | Batch output is written to the mounted host directory, not inside the container; check the `-v "$PWD:/data"` alias |
| `Species not in the built-in table` | Not among the 38 `chemo-rxn` species; run `chemo-rxn table` |

---

## 8. Original contributions and acknowledgements

**Implemented here**: ESOL cleaning and scaffold splitting; Chemprop training and baseline comparison; the `chemo-ai` CLI and Docker packaging; formula parsing, reaction balancing, temperature-corrected thermodynamics and the rule set for `chemo-rxn`; the 630-pair dataset, 14-dimensional feature design, pure-Python CART/random forest, applicability-domain logic and `explain` module for `chemo-bind`; offline builds, disconnected acceptance tests and documentation for all three images.

**Third-party frameworks and public data**: [Chemprop](https://github.com/chemprop/chemprop) (D-MPNN), [RDKit](https://www.rdkit.org/) (SMILES and descriptors), Typer, CPU PyTorch; the ESOL / Delaney solubility dataset; NIST / JANAF / CRC thermodynamic reference values.

License: MIT, see [LICENSE](LICENSE). Replace `chemo-suite contributors` with your own name if you want explicit attribution.
