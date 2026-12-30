# chemo-suite - Quick Guide for Recipients

This folder contains three chemistry tools that run in a terminal, like YOLO: you type one command and get a result. Everything runs **offline** once installed. You need a Linux virtual machine (x86_64) with Docker - no WSL, no GPU, no internet during use.

---

## 1. What is in the package

Six files to download from the GitHub Release:

| File | What it is |
|---|---|
| `chemo-ai_v1.0.0.tar.gz` | Solubility prediction tool, 706 MB |
| `chemo-rxn_v1.0.0.tar.gz` | Bond / reaction analysis tool, 188 MB |
| `chemo-bind_v1.0.0.tar.gz` | Binding classifier, 188 MB |
| `chemo-ai_v1.0.0.sha256`, `chemo-rxn_v1.0.0.sha256`, `chemo-bind_v1.0.0.sha256` | Integrity check codes for the three files |

A `.tar.gz` is a packed "installed software box": Python, the models and the trained weights are already inside. You do not install Python, PyTorch or RDKit yourself. Docker is the only thing you need on the computer.

---

## 2. What the three tools do, in plain English

| Tool | Question it answers | Example |
|---|---|---|
| `chemo-ai` | How soluble is this molecule in water? | `CCO` gives `logS_pred: 0.064` |
| `chemo-rxn` | Can these two species form a bond or react? What is produced? | `C` + `O` gives CO, bond order 3, 1072 kJ/mol |
| `chemo-bind` | Given what it learned from examples, does this pair bind? | `He` + `He` gives `can_bind: false` |

Two terms worth knowing:

- **SMILES**: a one-line text description of a molecule, e.g. `CCO` is ethanol, `c1ccccc1` is benzene. Used by `chemo-ai`.
- **Molecular formula**: e.g. `CO`, `H2O`, `C2H6`. Used by `chemo-rxn` and `chemo-bind`.

---

## 3. Set up the environment (once)

### Step 1 - check the architecture

```bash
uname -m
```

It must print `x86_64`. The images do not run on ARM.

### Step 2 - install Docker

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

If `download.docker.com` times out, use a mirror instead:

```bash
echo "deb [arch=$(dpkg --print-architecture) signed-by=/etc/apt/keyrings/docker.gpg] \
  https://mirrors.aliyun.com/docker-ce/linux/ubuntu $(. /etc/os-release && echo "$VERSION_CODENAME") stable" \
  | sudo tee /etc/apt/sources.list.d/docker.list > /dev/null
sudo apt-get update && sudo apt-get install -y docker-ce docker-ce-cli containerd.io
```

### Step 3 - get the six files into the virtual machine

Use a VMware/VirtualBox shared folder, or `scp`:

```bash
scp user@host:/path/to/chemo-*_v1.0.0.* ~/chemo/
```

### Step 4 - verify and import (once)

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

Each check must print `OK`. If it prints `FAILED`, download that file again.

### Step 5 - short commands (recommended)

```bash
cat >> ~/.bashrc <<'EOF'
alias chemo='docker run --rm -v "$PWD:/data" chemo-ai:v1.0.0'
alias chemo-rxn='docker run --rm chemo-rxn:v1.0.0'
alias chemo-bind='docker run --rm chemo-bind:v1.0.0'
EOF
source ~/.bashrc
```

If you skip this, write `docker run --rm chemo-rxn:v1.0.0 ...` in full every time.

---

## 4. Commands you can copy

### Tool 1 - solubility (`chemo-ai`)

```bash
chemo predict "CCO"
# {"smiles": "CCO", "logS_pred": 0.064, "formula": "C2H6O", "mw": 46.07}
```

`logS_pred` is log(mol/L): larger means more soluble. `formula` is the molecular formula, `mw` the molecular weight.

Batch mode - create `query.csv` in the current directory (first column must be named `smiles`):

```csv
smiles
CCO
c1ccccc1
```

```bash
chemo batch query.csv --out preds.csv
```

`preds.csv` appears in the current directory. An invalid SMILES returns an error with exit code 2.

### Tool 2 - bonding and reactions (`chemo-rxn`)

```bash
chemo-rxn bond C O                # can_bind: true, product CO, bond order 3, 1072 kJ/mol
chemo-rxn react CO H2O            # CO + H2O <=> CO2 + H2, water-gas shift, dG = -28.62 kJ/mol
chemo-rxn react CO H2O --T 500    # dG(500 K) = -20.13 kJ/mol, K ~ 127
chemo-rxn bond CO H2O             # weak non-covalent complex, no new covalent bond
chemo-rxn table                   # list built-in species and rules
```

The `react` output also gives dH, dG, equilibrium constant, oxidation-state changes, catalysts/temperature and a kinetics note.

### Tool 3 - binding classifier (`chemo-bind`)

```bash
chemo-bind predict C O            # can_bind: true, covalent_bond, probability 0.914
chemo-bind predict He He          # can_bind: false (closed shell)
chemo-bind predict CO H2O         # chemical_reaction + noncovalent_binding, with rule evidence
chemo-bind predict C2H6 O2        # unfamiliar pair: tendency + applicability-domain warning
chemo-bind explain                # what binding vs. non-binding molecules tend to look like
```

### Which command do I want?

| I want to... | Use |
|---|---|
| Know how soluble a molecule is | `chemo predict "SMILES"` |
| Predict many molecules at once | `chemo batch query.csv` |
| Know whether two atoms form a bond | `chemo-rxn bond A B` |
| Know whether two molecules react and what is produced | `chemo-rxn react A B` |
| Guess whether an unfamiliar pair binds | `chemo-bind predict A B` |
| Understand what the model learned | `chemo-bind explain` |

---

## 5. What it can and cannot do

**Can do**: predict solubility from SMILES; check bond order, bond energy, balanced equations, dH/dG and reaction type within a 38-species handbook; show fully offline, reproducible results with a hand-written machine-learning classifier trained on 630 example pairs.

**Cannot do**:

1. Solubility values are estimates, not measurements (error about +/-0.95 log units).
2. dG < 0 only means thermodynamically favorable - not fast. CO + H2O needs a catalyst and heat.
3. `chemo-rxn` only knows 38 species and 28 rules; anything else returns an explicit "not in the built-in table" error instead of inventing an answer.
4. `chemo-bind` learned from rules, so it cannot discover new chemistry. It is known to misclassify Fe + O2 and glucose + O2. Treat it as a demonstration, not a prediction service.
5. `chemo-bind` needs a pair of molecules; a single molecule has no "bindable" property on its own.

---

## 6. When something goes wrong

| Message | Fix |
|---|---|
| `docker: command not found` | Install Docker, then run `newgrp docker` |
| `permission denied ... Docker daemon` | `sudo usermod -aG docker $USER && newgrp docker` |
| `sha256sum: FAILED` | Transfer was corrupted; copy the file again |
| `preds.csv` missing | Look in the current directory; the alias must mount `-v "$PWD:/data"` |
| `Species not in the built-in table` | Check the species list with `chemo-rxn table` |
| Exit code 2 on `predict` | SMILES is invalid; check the string |

Note: the pre-built Release images emit the original Chinese label strings for binding types and reaction names; the English source in the repository produces English labels after rebuilding from the Dockerfiles.
