# Local setup: DentiFlow science fair project

How to get this project onto your own computer, connect it to GitHub, and run the CFD pipeline.

- **GitHub repo:** https://github.com/adityatummala5/sanhita-s-science-fair-project
- **Default branch:** `main`
- **Visibility:** public. Anyone can clone it. Only collaborators can push.

---

## 1. Install the tools (one time)

| Tool | Why | Get it |
|---|---|---|
| **Git** | Version control | macOS: `xcode-select --install`. Windows: https://git-scm.com/download/win. Linux: `sudo apt install git` |
| **GitHub CLI (`gh`)** | Easiest way to log in to GitHub from the terminal (optional but recommended) | https://cli.github.com |
| **Python 3.10 or newer** | Runs the pipeline | https://www.python.org/downloads/ (on Windows, tick "Add Python to PATH") |
| **Docker Desktop** | Runs OpenFOAM, the CFD solver | https://www.docker.com/products/docker-desktop/ |

Check them:

```bash
git --version
```

```bash
python3 --version
```

```bash
docker --version
```

On Windows, use `py` instead of `python3` throughout this guide.

Tell Git who you are. Commits are labelled with this:

```bash
git config --global user.name "Your Name"
```

```bash
git config --global user.email "you@example.com"
```

---

## 2. Get push access

Skip this if you only need to read and run the code.

1. **The repo owner** (`adityatummala5`) opens the repo on GitHub, goes to **Settings → Collaborators → Add people**, and invites your GitHub username.
2. **You** accept the invite from the email or from https://github.com/notifications.
3. Log in from the terminal. GitHub no longer accepts your account password for `git push`, so use one of these:

   **Option A: GitHub CLI (recommended).** Pick *GitHub.com → HTTPS → Login with a web browser*:

   ```bash
   gh auth login
   ```

   ```bash
   gh auth setup-git
   ```

   **Option B: Personal access token.** Create one at GitHub → Settings → Developer settings → Personal access tokens → *Fine-grained*, with **Contents: Read and write** on this repo. Paste it as the password the first time `git push` asks. Git's credential manager remembers it.

   **Option C: SSH key.** Follow https://docs.github.com/en/authentication/connecting-to-github-with-ssh and clone with the SSH URL in step 3 below instead.

---

## 3. Clone the repo

Go to the folder where you want the project, then clone:

```bash
git clone https://github.com/adityatummala5/sanhita-s-science-fair-project.git
```

SSH users:

```bash
git clone git@github.com:adityatummala5/sanhita-s-science-fair-project.git
```

```bash
cd sanhita-s-science-fair-project
```

The download is about 80 MB (STL files, results GIFs and their history). Confirm the connection:

```bash
git remote -v
```

You should see `origin  https://github.com/adityatummala5/sanhita-s-science-fair-project.git` for both fetch and push.

### Already have the files in a folder that isn't a Git repo?

Don't try to turn that folder into the repo in place: Git will refuse to overwrite your files, and it's easy to lose work. Instead:

1. Clone fresh into a new folder (as above).
2. Copy any files you changed or added from the old folder into the clone.
3. Run `git status` to see what differs, then commit (section 6).

---

## 4. Set up Python

From the repo folder, create a virtual environment so the packages don't clash with anything else on your machine.

macOS / Linux:

```bash
python3 -m venv .venv
```

```bash
source .venv/bin/activate
```

Windows (PowerShell):

```bash
py -m venv .venv
```

```bash
.venv\Scripts\Activate.ps1
```

Then install the packages (same on every OS):

```bash
pip install -r cfd/requirements.txt
```

Run `source .venv/bin/activate` (or the Windows equivalent) again each time you open a new terminal. `.venv` is local only; don't commit it. Add it to a root `.gitignore` if `git status` lists it.

---

## 5. Set up OpenFOAM (via Docker) and check everything works

1. Start Docker Desktop and wait until it says it is running.
2. Check that Docker responds:

   ```bash
   docker info
   ```

3. The first CFD run downloads the `opencfd/openfoam-default:2406` image (about 500 MB) automatically. To fetch it now instead:

   ```bash
   docker pull opencfd/openfoam-default:2406
   ```

All pipeline commands run from the `cfd/` folder:

```bash
cd cfd
```

**Check 1: Python and the config.** This should print 14 designs (`validation_poiseuille`, `bare`, … `D8_reversed`):

```bash
python3 run.py --list
```

**Check 2: geometry.** Builds the cleaned stent STLs into `geometry_out/` in seconds. Expect lines like `geometry ok ... watertight=True`:

```bash
python3 run.py --geometry-only
```

**Check 3: the solver.** Runs the empty-vessel validation case (a few minutes). The wall shear stress and pressure drop should come out within ~3% of the exact Poiseuille values:

```bash
python3 run.py --mode steady --preset coarse --only validation_poiseuille
```

If all three pass, the setup is complete. `cfd/README.md` covers the full experiment, every option, and how long each run takes.

> **Note:** Check 2 regenerates `geometry_out/preview.png`, so `git status` will show it as modified. Commit it if you changed a design; otherwise discard it with `git checkout -- cfd/geometry_out/preview.png`.

> **Apple Silicon Macs (M1–M4):** if Docker warns that the image is for `linux/amd64`, it will still run, but under emulation and noticeably slower. Long pulsatile runs are better done on an Intel/AMD machine or a lab workstation.

---

## 6. Day-to-day Git workflow

Before starting work, get the latest changes:

```bash
git pull
```

After making changes, see what changed:

```bash
git status
```

Stage and commit. Quote file names that contain spaces:

```bash
git add cfd/config/experiment.json "stent fr.stl"
```

```bash
git commit -m "Short description of what changed"
```

Upload to GitHub:

```bash
git push
```

**Working on a branch** (recommended for bigger changes, so `main` stays working):

```bash
git switch -c my-change
```

```bash
git push -u origin my-change
```

Then open a pull request on GitHub to merge it into `main`.

**Current branches on GitHub:** `main` holds the whole coronary stent project (consolidated 14 December 2026). The `claude/*` EVAR branches hold out-of-scope aortic stent graft work. Start from `main`.

---

## 7. What is *not* in the repo (and how to get it back)

These are git-ignored because they are large and fully reproducible:

| Not in Git | Regenerate with |
|---|---|
| `cfd/runs/` (full OpenFOAM cases) | Re-run the relevant `run.py` / `compare_platelets.py` command |
| `cfd/geometry_out/*.stl` | `python3 run.py --geometry-only` |
| `cfd/results/**/frames.npz` (platelet frame cache) | Re-run the platelet stage |

The final metrics, CSVs, PNGs and GIFs under `cfd/results/` **are** committed, so you can look at the results without re-running anything.

---

## 8. Troubleshooting

| Problem | Fix |
|---|---|
| `git push` → `Permission denied` or `403` | You aren't a collaborator yet (section 2), or you're logged in as a different GitHub account. Run `gh auth status` to see which account. |
| `git push` → `Support for password authentication was removed` | Use `gh auth login` or a personal access token, not your password (section 2). |
| `git push` → `rejected ... fetch first` | Someone else pushed. Run `git pull`, resolve any conflicts, then `git push`. |
| `ModuleNotFoundError: No module named 'numpy'` | The virtual environment isn't active. Activate it (section 4), or run `pip install -r cfd/requirements.txt`. |
| `Docker is installed but not running` | Open Docker Desktop and wait for it to finish starting. |
| `python3` not found on Windows | Use `py`. |
| Using a native OpenFOAM install instead of Docker | Pass `--backend native` and set `FOAM_BASHRC=/path/to/openfoam/etc/bashrc`. It must be openfoam.com **v2206 or newer**. Don't use Ubuntu's `apt install openfoam` (v1912): it can't compute wall shear stress. |
| Files with spaces (`stent fr.stl`, `cad models/`) break a command | Put the path in quotes. |
