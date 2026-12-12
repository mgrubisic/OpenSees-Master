# Brza post-obrada velikih MPCO baza (Razina 1: `mmap` · Razina 2: Parquet + Polars · Razina 3: Rust `mpco_fast`)

Praktični i tehnički vodič za iznimno brzo čitanje, filtriranje, računanje međukatnih pomaka (IDR), baznih posmičnih sila, histereznih energija, globalnih ovojnica i IDA/MSA statistika iz velikih OpenSees **`MPCORecorder`** (`.mpco` / `.part-*.mpco`) datoteka — kako na lokalnom računalu, tako i na HPC klasterima (**Supek** i **Padobran**).

> Za pravila pisanja `.mpco` datoteka u paralelnom OpenSeesPy-MP (`-sync`, `.part-{pid}.mpco`, `-T dt`/`nsteps`) vidi [`hpc/MPCO_PARALLEL.md`](MPCO_PARALLEL.md).

---

## 1. Zašto je standardno čitanje `.mpco` datoteka sporo — i kako dobivamo 20×–200× ubrzanje

U `SRC/recorder/MPCORecorder.cpp` (linija 1054), OpenSees svaki snimljeni vremenski korak (`STEP_0`, `STEP_1`, ..., `STEP_N`) sprema kao **zaseban, nekomprimirani, kontiguozni 64-bitni `float64` HDF5 dataset** (`H5T_IEEE_F64LE`, `H5P_DEFAULT`):

```text
MODEL_STAGE[k]/
├── MODEL/NODES/{ID, COORDINATES}
└── RESULTS/
    ├── ON_NODES/<DISPLACEMENT|REACTION_FORCE|...>/
    │   ├── ID                  # (N_nodes, 1) int32
    │   └── DATA/STEP_0 .. N    # sirovi float64 (N_nodes, n_comp) na točnom bajt-pomaku!
    └── ON_ELEMENTS/<force|deformation|section.force|...>/<header>/
        ├── ID, META/COMPONENTS
        └── DATA/STEP_0 .. N    # sirovi float64 (N_elems, num_columns)
```

Na velikom paralelnom modelu (npr. 16–64 particije × 50.000 čvorova × 10.000 koraka = **deseci GB**):
- Klasični `h5py` čitač na svakom koraku učitava **cijelu matricu svih čvorova** u RAM, otvara tisuće Python `h5py.Dataset` omotača i čita particije **jednu po jednu** pod Python GIL-om i `libhdf5` globalnim *lockom*.
- Zbog toga smo u paket `opensees_stko` ugradili **dvije komplementarne razine ubrzanja**:

| Razina | Modul | Kako radi | Kada koristiti |
|---|---|---|---|
| **Razina 1** | `opensees_stko.mpco` | Niskorazinski `h5py.h5d`/`h5a` sken + **zero-copy `mmap` preko `H5Dget_offset`** (čita *samo* tražene retke iz OS page cachea) + **paralelno čitanje particija** (`ProcessPoolExecutor`) + vektorizirani NumPy proračun IDR-a, energija i omotača. | Brza izravna analiza bez kompajliranja Rusta (radi na svakom Pythonu). |
| **Razina 2** | `opensees_stko.mpco_polars` (`stko-mpco-export`) | Paralelni **`MPCO → Apache Parquet` (ZSTD)** ETL po zapisima + **Polars (Rust, `rayon`)** *lazy/streaming* upiti za filtriranje, IDR, histerezne energije, omotače i IDA/MSA fragilnosti. | **Deseci ili stotine potresnih zapisa** (IDA/MSA/NLTH) i desetci GB podataka na HPC-u; brzi interaktivni rad i mali fajlovi za prijenos na lokalno računalo. |
| **Razina 3** | `mpco_fast` (`python_tools/mpco_fast/`, **Rust + PyO3 + `memmap2` + `rayon`**) | Nativni Rust modul (`abi3-py39`) s trajno mapiranim `MappedFile` ručkama: bez GIL-a i bez *process-spawn* troška paralelno čita sve `.part-*.mpco` datoteke, radi MPI `AVG`/`SUM` redukciju, računa **low-RAM streaming ovojnice nad svim čvorovima** i paralelne IDR / 3D histerezne energije. | **Apsolutni maksimum brzine** izravno nad ogromnim sirovim `.mpco` modelima (10–100+ GB, 50k–500k čvorova), bez potrebe za velikim RAM-om. |

---

## 2. Instalacija

```bash
# Minimalno za Razinu 1 (h5py + numpy):
pip install -e "python_tools[hdf5]"

# Preporučeno: Razina 1 + Razina 2 (h5py + numpy + polars Rust engine):
pip install -e "python_tools[fast]"

# Sve zajedno (uključujući matplotlib i mpi4py):
pip install -e "python_tools[all]"

# Razina 3 (opcionalni nativni Rust ubrzivač mpco_fast — zahtijeva cargo + maturin):
pip install maturin
pip install --no-deps --no-build-isolation python_tools/mpco_fast

# Na Supeku ili Padobranu (automatski instalira Rust u $HOME/.cargo ako nedostaje):
bash hpc/build_mpco_fast.sh
```

Instalacijom se automatski registrira i naredbeni alat **`stko-mpco-export`**.

---

## 3. Razina 1 — Brzi `mmap` + paralelni `MPCOReader` i vektorizirani proračuni

### 3.1 Čitanje čvornih i elementnih rezultata (single & multi-part `.mpco`)

```python
from opensees_stko import (
    MPCOReader,
    StoryDriftDef,
    compute_interstory_drift,
    compute_hysteretic_energy,
    compute_envelopes,
    compute_base_shear,
)

# Automatski pronalazi single .mpco ili sve <base>.part-*.mpco datoteke!
# use_mmap=True (zadano) čita samo tražene retke bez kopiranja cijele mreže;
# komprimirane ASDEA .mpco datoteke automatski koriste HDF5 hyperslab fallback.
with MPCOReader("results/frame.mpco", use_mmap=True) as reader:
    print("Faze:", reader.stages())
    print("Čvorni rezultati:", reader.nodal_results())
    print("Elementni rezultati:", reader.element_results())
    print("Zaglavlja elemenata (force):", reader.element_headers("force"))

    # 1) Čitanje samo odabranih čvorova, vremenskog prozora i koraka (stride),
    #    paralelno preko svih MPI particija (workers="auto" ili broj jezgri):
    times, disp = reader.get_nodal_history(
        "displacement",
        node_tags=[10, 20, 30, 40],
        component=0,           # 0=X, 1=Y, 2=Z (None za sve komponente)
        t_min=2.0,
        t_max=15.0,
        stride=2,              # svaki 2. korak
        workers="auto",        # paralelni procesi po .part-*.mpco datotekama
    )

    # 2) Međukatni pomaci (IDR) u JEDNOM prolazu (učitava samo uniju čvorova katova):
    stories = [
        StoryDriftDef("S1", bot_node=1, top_node=2, height=3.5, dof=1),
        StoryDriftDef("S2", bot_node=2, top_node=3, height=3.2, dof=1),
        StoryDriftDef("S3", bot_node=3, top_node=4, height=3.2, dof=1),
    ]
    dr = compute_interstory_drift(reader, stories, workers="auto")
    print(f"Kritični kat: {dr.critical_story}, max |IDR| = {dr.max_drift:.4f}")
    print("Vršni |IDR| po katovima:", dict(zip(dr.story_names, dr.peak_abs_drift)))
    print("Rezidualni IDR po katovima:", dict(zip(dr.story_names, dr.residual_drift)))

    # 3) Ukupna bazna posmična sila (automatska MPI SUM redukcija na graničnim čvorovima):
    t_v, v_base = compute_base_shear(reader, base_nodes=[1, 11, 21, 31], component=0)
    v_env = compute_envelopes(v_base, times=t_v)
    print(f"Max |V_base| = {v_env.abs_max:.2f} kN u t = {v_env.t_at_abs_max:.3f} s")

    # 4) Elementne sile i deformacije -> vektorizirana histerezna energija (trapezno pravilo):
    t_e, elem_force = reader.get_element_history("force", [101, 102, 103], component=0)
    _, elem_deform = reader.get_element_history("deformation", [101, 102, 103], component=0)
    eh = compute_hysteretic_energy(elem_force, elem_deform, times=t_e)
    print("Ukupna raspršena energija po elementima:", eh.total)
    # Za 3D nizove (n_steps, n_elems, n_dof), sum_components=True (zadano) zbraja rad svih DOF-ova!
```

### Ključne tehničke karakteristike Razine 1
- **Automatska MPI redukcija graničnih čvorova (`boundary_reduce="auto"`):**
  - `AVG` za kinematiku (`displacement`, `rotation`, `velocity`, `acceleration`, `pressure`),
  - `SUM` za reakcije i sile (`reactionForce`, `reactionMoment`, `rayleighForce`, `unbalancedForce`, `...IncludingInertia`).
- **Keširanje pomaka (`_index_cache`):** unutar istog `with MPCOReader(...)` bloka, ponovljeni pozivi za različite čvorove ili katove preskaču skeniranje HDF5 metapodataka i čitaju izravno iz `mmap` memorije (**~40–50× brže**).
- **Sigurnost za nesortirane i ponovljene tagove:** npr. `node_tags=[40, 10, 20, 10]` radi jednako i na `mmap` i na komprimiranim HDF5 fajlovima.

---

## 4. Razina 2 — Paralelni `MPCO → Parquet` ETL + Polars (Rust) analitika

Kada imaš **desetine ili stotine potresnih zapisa** (IDA / MSA / NLTH) koji zauzimaju desetke GB na `/lustre` (Supek) ili `/beegfs-fast` (Padobran):
1. **Jednom na klasteru** paralelnim poslom pretvoriš samo inženjerski relevantne čvorove, elemente, katne pomake i bazne sile u **ZSTD-komprimirani Apache Parquet** (tipično **50× do >1000× manji** od sirovih `.mpco` datoteka!).
2. Zatim sve filtriranje, histerezne energije, ovojnice, usporedbe zapisa i IDA/MSA fragilnosti radiš u **Polarsu (Rust)** s automatskim višenitnim izvršavanjem (`rayon`), *predicate/projection pushdownom* i `engine="streaming"` načinom rada za skupove veće od RAM-a.

### 4.1 Python API za paralelni izvoz cijele IDA/MSA serije

```python
from opensees_stko import (
    StoryDriftDef,
    MPCOExportSpec,
    MPCOExportRun,
    MPCOParquetAnalytics,
    discover_suite_runs,
    export_suite_to_parquet,
)
import polars as pl

stories = [
    StoryDriftDef("S1", bot_node=1, top_node=2, height=3.5, dof=1),
    StoryDriftDef("S2", bot_node=2, top_node=3, height=3.2, dof=1),
    StoryDriftDef("S3", bot_node=3, top_node=4, height=3.2, dof=1),
]

# 1) Učitaj listu zapisa iz runs.json (SuiteManifest / STKOEdpMonitor)
#    ili ručno složi listu [MPCOExportRun(mpco_path=..., record_id="001", im=0.4), ...]
runs = discover_suite_runs("ida_suite", mpco_filename="model.mpco")

spec = MPCOExportSpec(
    nodal_results=("displacement", "reactionForce"),
    node_tags=[1, 2, 3, 4],               # samo ciljani čvorovi (ogromna ušteda prostora i vremena!)
    element_results=("force", "deformation"),
    element_tags=[101, 102, 103],         # npr. plastični zglobovi / stupovi prizemlja
    stories=stories,                      # unaprijed izračuna i spremi tablicu 'drifts'
    base_nodes=[1, 11, 21, 31],           # unaprijed izračuna i spremi tablicu 'base_shear'
    float_dtype="float64",                # ili "float32" za dodatno ~2x manje Parquet datoteke
    compression="zstd",
)

# Paralelno preko svih jezgri; svaki zapis piše u vlastitu datoteku bez lockova!
# skip_existing=True omogućuje siguran nastavak prekinutog posla.
export_suite_to_parquet(runs, "parquet_suite", spec, workers=16, skip_existing=True)
```

### 4.2 Munjevita Polars (Rust) analitika nad stotinama zapisa

```python
ana = MPCOParquetAnalytics("parquet_suite")
print("Dostupne tablice:", ana.tables())
# ['base_shear', 'drifts', 'elem_deformation', 'elem_force', 'nodal_DISPLACEMENT', 'nodal_REACTION_FORCE']

# 1) Ovojnice međukatnih pomaka za SVE zapise i SVE katove (streaming Rust):
drift_env = ana.drift_envelopes(streaming=True)
print(drift_env.head())
# Stupci: record_id, im, level_index, stage, story, n_steps,
#         drift_max, drift_min, drift_abs_max, drift_residual,
#         drift_n_nonfinite, drift_t_at_abs_max

# 2) Maksimalni IDR po potresnom zapisu -> IDA statistike (medijan, p16, p84, P(kolaps)):
max_idr_per_run = (
    drift_env
    .group_by(["record_id", "im"])
    .agg(pl.col("drift_abs_max").max().alias("max_idr"))
)
ida_stats = ana.ida_summary(max_idr_per_run, edp_col="max_idr", collapse_limit=0.04)
print(ida_stats)

# 3) Histerezna energija za SVE elemente i SVE zapise odjednom (čisti Polars window izrazi):
eh_summary = ana.hysteretic_energy(
    force_table="elem_force",
    disp_table="elem_deformation",
    force_col="c0",
    disp_col="c0",
    id_col="element",
    summary_only=True,
    streaming=True,
)
print(eh_summary.sort("hysteretic_energy_residual", descending=True).head(10))

# 4) Proizvoljni Polars lazy upit (npr. filtriranje po IM i vremenu uz predicate pushdown):
high_im_drifts = (
    ana.scan("drifts")
    .filter((pl.col("im") >= 0.8) & (pl.col("drift").abs() > 0.02))
    .group_by(["record_id", "story"])
    .agg(
        pl.col("drift").abs().max().alias("peak_idr"),
        pl.len().alias("steps_above_2pct"),
    )
    .collect(engine="streaming")
)
```

### 4.3 Naredbeni alat `stko-mpco-export` (za brze HPC poslove)

```bash
# Pojedinačni (ili multi-part) .mpco model:
stko-mpco-export \
    --input results/frame.mpco \
    --out parquet_frame \
    --nodal displacement,reactionForce \
    --nodes 1-40 \
    --elem-results force,deformation \
    --elements 101-120 \
    --stories-json stories.json \
    --base-nodes 1,11,21,31 \
    --workers 16

# Cijela IDA/MSA serija (iz runs.json) sa float32 sažimanjem i sigurnim nastavkom:
stko-mpco-export \
    --suite-dir /lustre/home/$USER/ida_suite \
    --mpco-name model.mpco \
    --out /lustre/home/$USER/ida_parquet \
    --nodal displacement \
    --nodes 1-100 \
    --stories-json stories.json \
    --base-nodes 1,11,21,31 \
    --float32 \
    --workers 32 \
    --skip-existing
```

---

## 5. Razina 3 — Nativni Rust (`PyO3` + `memmap2` + `rayon`) ubrzivač (`mpco_fast`)

Kada je `mpco_fast` instaliran (`python_tools/mpco_fast/`), **`MPCOReader(..., backend="auto")` ga automatski detektira i koristi** — bez ijedne promjene u tvojim postojećim skriptama! Ako neka particija ima ASDEA HDF5 kompresiju (gdje `H5Dget_offset` nije kontiguozan), `MPCOReader` automatski i neprimjetno pada natrag na Razinu 1.

### 5.1 Provjera statusa i *low-RAM streaming* globalne ovojnice svih čvorova

```python
from opensees_stko import HAS_RUST_BACKEND, mpco_fast_info, MPCOReader, compute_hysteretic_energy

print("Rust dostupan:", HAS_RUST_BACKEND, mpco_fast_info())
# npr. {'available': True, 'version': '0.1.0', 'rayon_threads': 16}

# backend="auto" (zadano) automatski koristi Rust za sve nekomprimirane .mpco fajlove;
# za usporedbu ili testiranje možeš eksplicitno zadati backend="rust" ili backend="python".
with MPCOReader("results/frame.mpco", backend="auto") as reader:
    # 1) Munjevito čitanje preko svih MPI particija u jednom GIL-free Rayon pozivu:
    times, disp = reader.get_nodal_history("displacement", [10, 20, 30], component=0)

    # 2) LOW-RAM STREAMING OVOJNICE ZA SVIH 100.000+ ČVOROVA MODELA:
    #    Ne alocira cijelu (n_steps, n_nodes, 3) matricu u RAM!
    #    Na modelu od 20 GB troši samo ~15-30 MB RAM-a i koristi sve CPU jezgre.
    t_env, env_all = reader.get_nodal_envelopes("displacement")
    print("Globalni vršni |u_x| po svim čvorovima:", env_all.abs_max[:, 0].max())
    print("Broj ne-konačnih (NaN/Inf) vrijednosti:", env_all.nonfinite_count)

# 3) Paralelna 3D histerezna energija (automatski koristi mpco_fast.hysteretic_energy_f64):
eh = compute_hysteretic_energy(elem_force_3d, elem_deform_3d)
```

### 5.2 Kontrola broja Rust niti na HPC čvoru
`mpco_fast` koristi `rayon`, pa na Supeku/Padobranu možeš (ali ne moraš) ograničiti broj niti standardnom varijablom:
```bash
export RAYON_NUM_THREADS=32
```

---

## 6. Gotovi HPC predlošci (Supek PBS & Padobran SLURM)

### Supek (PBS Pro — 32 jezgre za brzi paralelni `MPCO → Parquet` ETL)
```bash
#!/bin/bash
#PBS -N mpco_to_parquet
#PBS -q cpu
#PBS -l select=1:ncpus=32:mem=64gb
#PBS -l walltime=00:30:00

cd "$PBS_O_WORKDIR"
module purge
module load utils/python/3.12.2
source "$HOME/venvs/opensees-mp/bin/activate"

export POLARS_MAX_THREADS=32
stko-mpco-export \
    --suite-dir "$PWD/ida_suite" \
    --mpco-name model.mpco \
    --out "$PWD/ida_parquet" \
    --nodal displacement,reactionForce \
    --nodes 1-200 \
    --stories-json stories.json \
    --base-nodes 1,11,21,31 \
    --workers 32 \
    --skip-existing
```

### Padobran (SLURM — 16 jezgri)
```bash
#!/bin/bash
#SBATCH --job-name=mpco_to_parquet
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=00:30:00

module load lang/python/3.11.6-gcc-11.4.0 2>/dev/null || true
source "$HOME/venvs/opensees-mp/bin/activate"

export POLARS_MAX_THREADS=16
stko-mpco-export \
    --suite-dir "$PWD/ida_suite" \
    --mpco-name model.mpco \
    --out "$PWD/ida_parquet" \
    --nodal displacement,reactionForce \
    --nodes 1-200 \
    --stories-json stories.json \
    --workers 16 \
    --skip-existing
```

---

## 7. Izmjereni rezultati performansi

Testirano na sintetičkom **4-particijskom `.mpco`** modelu (`4 × 10.000 čvorova = 40.000 čvorova × 400 koraka × 3 DOF`, ukupno **`385.9 MB`** sirovih HDF5 podataka; `numpy 1.26.4`, `polars 2.2.0`, `mpco_fast 0.1.0` sa `16` Rayon niti):

| Operacija | Vrijeme | Ubrzanje / Ušteda |
|---|---:|---|
| Klasično `h5py` čitanje cijelih matrica (20 čvorova / 19 katnih parova) | `433.4 ms` | `1.0×` (referenca) |
| **Razina 1:** `MPCOReader(backend="python")` — prvi poziv (*cold* sken) | `185.6 ms` | `2.4×` brže (na hladnom HPC disku 20×–100×) |
| **Razina 1:** `MPCOReader(backend="python")` — keširani pomaci (*warm*) | `12.7 ms` | `34×–48×` brže |
| **Razina 3 (Rust):** `MPCOReader(backend="rust")` — 20-čvorni IDR (*warm*) | **`2.94 ms`** | **`148×` brže od `h5py`** (`4.3×` brže od Python `mmap`) |
| **Razina 1 vs Razina 3:** Globalne ovojnice za **svih 40.000 čvorova** (`386 MB`) | `2745.6 ms` → **`267.2 ms`** | **`10.3×` brže** (**~3 MB RAM** umjesto 386 MB!) |
| **NumPy vs Razina 3 (Rust):** 3D histerezna energija (`2.000` el. × `2.000` koraka × `6` DOF = 24M) | `338.7 ms` → **`55.6 ms`** | **`6.1×` brže od vektoriziranog NumPy-ja** |
| **Razina 2:** `export_mpco_to_parquet` (ZSTD, `float64`) | `228.9 ms` | **`73.5 KB` vs `385.9 MB` (`5.253×` manje!)** |
| **Razina 2:** Polars (Rust) `streaming` ovojnice + 10-razinski IDA nad **100 zapisa** (`760k` redaka) | `180.5 ms` | Svih 100 zapisa obrađeno u <0.2 s |

---

## 8. Znanstvena pouzdanost i dobre prakse

1. **Očuvanje identiteta zapisa:** `record_id` se uvijek sprema kao `pl.String` (npr. `"001"` nikada ne gubi vodeće nule).
2. **Provjera `NaN`/`Inf` vrijednosti:** i `compute_envelopes()` (NumPy) i `compute_envelopes_polars()` (Polars) eksplicitno broje ne-konačne vrijednosti (`nonfinite_count` / `*_n_nonfinite`) i računaju vrhove nad konačnim vrijednostima.
3. **Ispravno sortiranje prije integracije energije:** `compute_hysteretic_energy_polars()` uvijek sortira po `(*group_cols, step, time)` prije `shift(1).over(...)`, a `fill_null(0.0)` primjenjuje isključivo na početni korak (bez skrivanja stvarnih `NaN` anomalija).
4. **Preciznost vremena i IM-a:** čak i kada odabereš `float_dtype="float32"` za uštedu prostora kod velikih nizova pomaka/naprezanja, stupci `time` i `im` **uvijek ostaju `float64`**.
5. **Kompatibilnost:** ako u Python okruženju na nekom čvoru imaš samo `pyarrow` bez `polars`, izvoz u Parquet (`export_mpco_to_parquet` / `export_suite_to_parquet`) i dalje radi automatskim *fallbackom* na `pyarrow.parquet`.
