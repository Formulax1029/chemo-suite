# chemo-suite - Full Reference

Complete, plain-English reference for the three offline Docker CLI tools: environment setup, file transfer, every command, capability boundaries, troubleshooting, and maintenance (re-export / rebuild).

**One-line summary**: `chemo-ai` estimates solubility, `chemo-rxn` answers bond/reaction questions from a thermodynamic handbook, `chemo-bind` is a machine-learning classifier trained on example molecule pairs.

---

## 1. Files to hand to someone else

Six Release assets: the three `.tar.gz` images (706 MB + 188 MB + 188 MB) and their three `.sha256` check files. `chemo.bat` is Windows-only and is not needed on Linux. Documentation lives in the repository README and this folder.

The images are `linux/amd64` and run on Linux x86_64 virtual machines with Docker Engine; no WSL, no GPU, and no internet after import.

---

## 2. Environment setup (once, on the recipient's machine)

### Step 1 - architecture

```bash
uname -m        # must print x86_64
```

### Step 2 - Docker Engine

```bash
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

Mirror alternative when the official host times out:

```bash
echo "deb [arch=$(dpkg --print-architecture) signed-by=/etc/apt/keyrings/docker.gpg] \
  https://mirrors.aliyun.com/docker-ce/linux/ubuntu $(. /etc/os-release && echo "$VERSION_CODENAME") stable" \
  | sudo tee /etc/apt/sources.list.d/docker.list > /dev/null
sudo apt-get update && sudo apt-get install -y docker-ce docker-ce-cli containerd.io
```

### Step 3 - transfer the files

VMware/VirtualBox shared folder (e.g. `/mnt/hgfs/...`) or `scp`. Put all six in one directory such as `~/chemo`.

### Step 4 - verify and import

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

### Step 5 - short commands (YOLO-like feel)

```bash
cat >> ~/.bashrc <<'EOF'
alias chemo='docker run --rm -v "$PWD:/data" chemo-ai:v1.0.0'
alias chemo-rxn='docker run --rm chemo-rxn:v1.0.0'
alias chemo-bind='docker run --rm chemo-bind:v1.0.0'
EOF
source ~/.bashrc
```

---

## 3. Tools and commands

### 3.1 `chemo-ai` - solubility prediction

```bash
chemo predict "CCO"                       # {"smiles":"CCO","logS_pred":0.064,"formula":"C2H6O","mw":46.07}
chemo predict "c1ccccc1" --out result.json
```

`logS_pred` is estimated log(mol/L); higher is more soluble. `formula` and `mw` come from RDKit. Invalid SMILES: error plus exit code 2.

Batch mode - `query.csv` in the current directory, first column named `smiles`:

```csv
smiles
CCO
c1ccccc1
```

```bash
chemo batch query.csv --out preds.csv
```

Output is written to the host directory mounted with `-v "$PWD:/data"`.

### 3.2 `chemo-rxn` - bonding and reactions

```bash
chemo-rxn bond C O                 # product CO, bond order 3, 112.8 pm, 1072 kJ/mol
chemo-rxn bond CO H2O              # weak non-covalent complex, no new covalent bond
chemo-rxn react CO H2O             # CO + H2O <=> CO2 + H2; dH -41.15, dG -28.62 kJ/mol
chemo-rxn react CO H2O --T 500     # dG(500 K) = -20.13 kJ/mol, K ~ 127
chemo-rxn react HCOOH              # two competing pathways (dehydration / dehydrogenation)
chemo-rxn table                    # 38 species, 9 bond parameter sets, 4 complexes, 28 rules
```

`react` returns the balanced equation, reaction type, name, dH(298), dG(298), dG(T), equilibrium constant, oxidation-state changes, conditions, and a kinetics note. `--T` sets the temperature in kelvin (default 298.15).

Unknown species return an explicit error with exit code 2; the tool never invents products.

### 3.3 `chemo-bind` - binding classifier

```bash
chemo-bind predict C O             # can_bind: true, covalent_bond, probability 0.914
chemo-bind predict He He           # can_bind: false (closed shell, bond order 0)
chemo-bind predict CO H2O          # chemical_reaction + noncovalent_binding, with rule evidence
chemo-bind predict C2H6 O2         # out-of-table pair, tendency + applicability domain
chemo-bind explain                 # feature importance and positive/negative patterns
```

`predict` prints the binding type probabilities, key features, rule evidence, and `applicability_domain` (`in_domain` / `out_of_domain`). `explain` lists the 14 features ranked by importance and the characteristic differences between binding and non-binding pairs.

### 3.4 Quick chooser

| Question | Command |
|---|---|
| Is this molecule soluble? | `chemo predict "SMILES"` |
| Many molecules at once? | `chemo batch query.csv` |
| Do two atoms form a bond? | `chemo-rxn bond A B` |
| Do two molecules react, and what forms? | `chemo-rxn react A B` |
| Does an unfamiliar pair bind? | `chemo-bind predict A B` |
| What patterns did the model learn? | `chemo-bind explain` |

---

## 4. Troubleshooting

| Symptom | Cause / fix |
|---|---|
| `docker: command not found` | Docker not installed or `newgrp docker` not run |
| `permission denied ... Docker daemon` | `sudo usermod -aG docker $USER && newgrp docker` |
| `sha256sum: FAILED` | Corrupt transfer; copy again |
| `preds.csv` missing | Check the host current directory and the `-v "$PWD:/data"` mount |
| `Species not in the built-in table` | Only 38 species supported; `chemo-rxn table` |
| Exit code 2 | Invalid SMILES (chemo-ai) or unrecognized species (chemo-rxn / chemo-bind) |

---

## 5. Capability boundaries

1. `chemo-ai` LogS is an estimate with about +/-0.95 log-unit error, not an experimental value.
2. dG < 0 in `chemo-rxn` means thermodynamically favorable, not kinetically fast.
3. `chemo-rxn` covers 38 species / 28 rules; everything else returns an explicit error.
4. `chemo-bind` is a teaching-grade demo: labels come from rules, positive samples are few (14 covalent, 37 reaction, 4 non-covalent), and it misclassifies `Fe O2` and `C6H12O6 O2`. Verify with xTB/DFT or experiment before any real use.
5. Binding prediction requires a pair of molecules.
6. Images are x86_64 only; Docker is the sole host-side dependency.

**Methods**: ESOL 1117 molecules, scaffold split 893/111/113, Chemprop D-MPNN (test RMSE 0.946, R2 0.765) vs. ECFP4 + random forest baseline (1.761 / 0.211); `chemo-rxn` uses NIST/JANAF/CRC data; `chemo-bind` uses 630 pairs, 14 features and three hand-written random forests (balanced accuracy 0.971 / 0.698 / 0.913).

---

## 6. Maintenance (author's machine only)

Re-export an image without rebuilding:

```bash
docker save chemo-ai:v1.0.0 | gzip -n > chemo-ai_v1.0.0.tar.gz
sha256sum chemo-ai_v1.0.0.tar.gz > chemo-ai_v1.0.0.sha256
```

Use `gzip -n` so repeated exports produce identical bytes (the default writes a timestamp, which changes the checksum).

Rebuild from source after changing code:

```bash
cd chemo-rxn && docker build -t chemo-rxn:v1.0.0 .
cd ../chemo-bind && docker build -t chemo-bind:v1.0.0 .
cd ../chemo-ai && docker build -t chemo-ai:v1.0.0 .    # needs ckpt/model_0/best.pt
```

The `.tar.gz` files are only "shipping boxes": deleting them does not remove the images already loaded inside `/var/lib/docker`. The pre-built v1.0.0 images emit the original Chinese labels; the English sources in this repository produce English labels after a rebuild.
