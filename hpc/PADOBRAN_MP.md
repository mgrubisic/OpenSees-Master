# OpenSeesPy-MP na HPC klasteru Padobran (Srce)

Trajna tehnička dokumentacija za izgradnju, održavanje i pokretanje paralelnog **OpenSeesPy (MP)** na klasteru **Padobran** (`padobran.srce.hr`) iz repozitorija `mgrubisic/OpenSees-Master`.

---

## 1. Verificirana arhitektura i resursi Padobrana

Podaci prikupljeni izravnim uvidom na `padobran.srce.hr` (prosinac 2026.):

| Svojstvo | Vrijednost |
|---|---|
| **Pristupni čvor** | `padobran.srce.hr` (16 CPU jezgri, 62 GiB RAM, puni izlaz na internet/GitHub) |
| **Operacijski sustav** | Rocky Linux 8.10 (Green Obsidian), kernel `4.18.0`, `glibc 2.28` |
| **Standardni računalni čvorovi** (`cpu`, `cpu_30`, `cpu_180`) | **128 fizičkih jezgri/čvor** (`2 × AMD EPYC 7713` 64-Core Processor, Zen 3 / `znver3`, AVX2 + FMA, bez SMT-a), **486 GB RAM** (~475 GiB) |
| **Veliki memorijski čvor** (`bigmem` / `bigmem01`) | **128 jezgri**, **~1.9 TB RAM** (`1,958,255 MB`) — za modele s milijunima DOF-ova kada MUMPS LU faktori ne stanu u 475 GB |
| **Topologija EPYC 7713** | 64 jezgre po socketu = **8 CCD/CCX čipleta × 8 jezgri** (svaki čiplet ima 32 MB dijeljenog L3 cachea; ukupno 256 MB L3 po procesoru) |
| **Mrežna interkonekcija** | Standardni Ethernet (nema InfiniBand/Slingshot) → **svi paralelni poslovi trebaju ostati unutar 1 čvora** (`select=1:ncpus=64` ili `128`) |
| **Datotečni sustavi** | `/beegfs` (`$HOME`, 384 TB ukupno) i `/beegfs-fast` (80 TB, brži I/O — preporučeno za velike `.mpco` i recorder datoteke) |
| **Upravljanje poslovima** | **OpenPBS** (`/opt/pbs/bin/qsub`, `qstat`, `pbsnodes`), projekt `-P NR-2026-09-014` |
| **Redovi (queues)** | `cpu` (walltime do **7 dana** / 168 h), `cpu_30` (do **30 dana** / 720 h), `cpu_180` (do **180 dana**), `bigmem` (do 7 dana, 1.9 TB RAM) |

### Verificirani sistemski moduli na Padobranu

| Modul | Verzija / detalji | Uloga u OpenSeesPy-MP buildu |
|---|---|---|
| `utils/gcc/12` | GCC / G++ / GFortran **12.2.1** (`/opt/rh/gcc-toolset-12`) | Prevoditelj s `-O3 -march=znver3` |
| `mpi/openmpi-x86_64` | **Open MPI 4.1.1** (`/usr/lib64/openmpi`) | MPI implementacija (provjereno kompatibilna s `gfortran 12.2.1` za `use mpi` i `mpif.h`) |
| `libs/openblas/0.3.21` | **OpenBLAS 0.3.21 (`zenp`)** (`/apps/libs/openblas/0.3.21/lib/libopenblas_zenp-r0.3.21.so`) | AMD Zen-optimizirani BLAS/LAPACK s `libgomp` (OpenMP) |
| `libs/scalapack/2.1.0` | **ScaLAPACK 2.1.0** (`/apps/libs/scalapack/2.1.0/lib/libscalapack.so`) | Distribuirani ScaLAPACK za MUMPS (već linkan s OpenMPI 4.1.1 i OpenBLAS-om) |
| `libs/hdf5/1.14.6` | **HDF5 1.14.6** (`/apps/libs/hdf5/1.14.6`) | Nativna podrška za `_HDF5`, `_H5DRM` i `MPCORecorder` (`.mpco`) |
| `utils/python/3.12.2` | **Python 3.12.2** (`/apps/utils/python/3.12.2`) | Python okruženje (isti modul kao postojeći `~/venvs/opensees`) |
| Sistemski RPM paketi | `cmake 3.26.5`, `tcl-devel 8.6.8`, `zlib-devel 1.2.11` | Nije potreban Conan na Padobranu |

*(Na Padobranu postoje i `utils/intel-oneapi-mkl/2023.2.0`, `utils/intel-oneapi-mpi/2023.10.0` te `utils/amd-aocl/4.1`, no kombinacija **GCC 12 + OpenMPI 4.1.1 + Zen OpenBLAS 0.3.21 + ScaLAPACK 2.1.0** izravno je usklađena s OpenPBS-om, bez Intel CPU-dispatch penala na AMD EPYC-u i bez sukoba dretvi jer i MUMPS i OpenBLAS koriste `libgomp`.)*

### Lokalno izgrađene ovisnosti (`~/opt/opensees-mp-deps/`)

Na Padobranu ne postoje sistemski moduli za **METIS 5**, **MUMPS** ni **Eigen 3**, pa ih skripta `hpc/build_padobran_mp.sh` jednom gradi i trajno sprema u `~/opt/opensees-mp-deps/`:

1. **Eigen 3.4.0** (`$DEPS_DIR/eigen`) — samo zaglavlja (`Eigen3Config.cmake`).
2. **METIS 5.1.0** (`$DEPS_DIR/metis`) — **32-bitni `idx_t`** (`IDXTYPEWIDTH 32`, `-fPIC -O3 -march=znver3`). Nužan i za `ops.partition()` i za MUMPS renumeraciju (`ICNTL(7)=5`).
3. **MUMPS 5.5.1** (`$DEPS_DIR/mumps-build` iz `OpenSees/mumps`) — građen s **MPI + OpenMP + METIS 5 + PORD + ScaLAPACK + Zen OpenBLAS** (`-Darith=d -Dparallel=ON -Dopenmp=ON`, `-fPIC -O3 -march=znver3`).

---

## 2. Zašto `openseespy-grit` s (Test)PyPI-ja ne može zamijeniti HPC MPI build

1. **ABI i launcher nekompatibilnost MPI-ja:** `libmpi.so` nije binarno kompatibilan između OpenMPI, MPICH i Intel MPI, a tijesno je vezan uz OpenPBS / PMIx pokretač (`mpirun`/`mpiexec`). Ako `auditwheel repair` zapakira vlastiti `libmpi.so` u `manylinux` wheel, pokretanje preko Padobranovog `mpiexec` rezultira time da svaki od 64 procesa vidi `rank=0, np=1` ili padne pri `MPI_Init`.
2. **Performanse na AMD EPYC 7713:** generički Linux `manylinux_2_28` wheel u `.github/workflows/build_test.yml` kompiliran je za generički x86_64 i pada na ugrađeni jednoprocesni Fortran `OTHER/BLAS` / `OTHER/LAPACK`, dok Padobran build koristi `-O3 -march=znver3`, Zen OpenBLAS, ScaLAPACK i MUMPS s METIS 5 + OpenMP.
3. **Izolacija okruženja:**
   - **`~/venvs/opensees`** ostaje netaknut za serijske poslove (`openseespy-grit` s TestPyPI/PyPI).
   - **`~/venvs/opensees-mp`** sadrži paralelni OpenSeesPy-MP build (+ `mpi4py`, `numpy`, `scipy`, `h5py`, `matplotlib`).

---

## 3. Promjene u repozitoriju `OpenSees-Master`

Sve promjene su izolirane iza CMake opcije **`-DOPS_PARALLEL_PYTHON=ON`** (zadano **`OFF`**), pa postojeći Windows/Linux CI workflowi (`build_test.yml`, `build_cmake.yml`) i objava na (Test)PyPI ostaju **100% netaknuti**:

- **`CMakeLists.txt`**:
  - Dodana opcija `OPS_PARALLEL_PYTHON` (zadano `OFF`).
  - Kada je `OPS_PARALLEL_PYTHON=ON` (ili zadan `-DMETIS_DIR=...`):
    - Isključuje se zastarjeli ugrađeni `OTHER/METIS` (METIS 4.0.1 iz 1998.) iz globalnog globa zaglavlja i builda te se linka vanjski **METIS 5.x** s `_USE_METIS_5p1`.
    - Globalno se definiraju `_PARALLEL_INTERPRETERS` i `_MUMPS` kako bi se `OBJECT` biblioteke (`OPS_INTERPRETER`, `OPS_Analysis`, `OPS_Domain`, `OPS_PFEM`, `OPS_SysOfEqn`) kompilirale s MPI/MP podrškom.
    - Cilju `OpenSeesPy` dodaju se svi paralelni izvori (`MPI_ChannelAddress.cpp`, `MPI_Channel.cpp`, `MPI_MachineBroker.cpp`, `PartitionedDomain*.cpp`, `ActorSubdomain.cpp`, `ShadowSubdomain.cpp`, `MPIDiagonal*.cpp`, `Mumps*.cpp`, `DistributedSuperLU.cpp`, `DistributedSparseGen*.cpp`) i povezuju `MUMPS`, `METIS 5`, `SUPERLU_DIST`, `ScaLAPACK`, `OpenBLAS`, `MPI` i `OpenMP`.
    - Podržava i `-DMUMPS_INCLUDE_DIR` / `-DMUMPS_LIBRARIES` te automatsko prepoznavanje `include/dmumps_c.h` i `_deps/mumps-src/include`.
    - **Namjerno se NE definira `_OPENMPI`**, pa `MumpsParallelSolver` koristi standardni `MPI_Comm_c2f(MPI_COMM_WORLD)` (radi na OpenMPI, MPICH i Intel MPI).
- **C++ popravci u `SRC/`**:
  1. `SRC/interpreter/OpenSeesCommands.cpp`: ispravljen uvjet `OPS_GetNumRemainingInputArgs() >= 2` (ranije `> 2`, zbog čega su se `-ICNTL14`, `-ICNTL7` i `-matrixType` tiho ignorirali!) i deklaracija `MumpsSOE *theSOE` u sekvencijalnoj grani.
  2. `SRC/interpreter/OpenSeesMiscCommands.cpp`: ispravljen bug gdje je `-ufactor` u `ops.partition()` upisivao u `&ncuts` umjesto `&ufactor`; dodan `static_assert(sizeof(idx_t) == sizeof(int))` da spriječi tiho oštećenje memorije s 64-bitnim METIS-om.
  3. `SRC/actor/machineBroker/MPI_MachineBroker.cpp`: dodana provjera `MPI_Finalized` prije `MPI_Finalize()`, čime je omogućen siguran suživot `openseespy` i `mpi4py` u istoj Python skripti.
  4. `SRC/recorder/MPCORecorder.cpp`: dodana opt-in opcija `-sync` za MPI sinkronizaciju `MODEL_STAGE[k]` u `_PARALLEL_INTERPRETERS` kod faznih/erozijskih analiza (detalji u [`hpc/MPCO_PARALLEL.md`](MPCO_PARALLEL.md)).

---

## 4. Podržani paralelni solveri i značajke u novom OpenSeesPy-MP buildu

| Namjena | Naredba u OpenSeesPy | Napomena |
|---|---|---|
| **Implicitni — opći/simetrični veliki modeli** | `ops.system('Mumps', '-ICNTL7', 5, '-ICNTL14', 80, '-matrixType', 1)` | `ICNTL7=5` koristi **METIS 5** (najmanji fill-in za 3D); `matrixType`: `0`=nesimetrična, `1`=SPD, `2`=opća simetrična; `ICNTL14` povećati na `100`–`200` ako MUMPS javi grešku `-8`/`-9` |
| **Implicitni — profilni SPD** | `ops.system('ParallelProfileSPD')` | Distribuirani profilni direktni solver |
| **Eksplicitni — veliki DOF** | `ops.system('MPIDiagonal')` | Distribuirani dijagonalni sustav (halo razmjena samo sa susjedima); koristiti s `ExplicitDifference`, `CentralDifference` ili `ExplicitBathe` |
| **Eksterni Python solveri** | `ops.system('PythonSparse', {'solver': ..., 'scheme': 'CSR'})` | Zero-copy sučelje za vanjske solvere (npr. MKL PARDISO, SciPy, PETSc/AMG) |
| **Particioniranje** | `ops.partition()` ili ručno preko `ops.getPID()` / `ops.getNP()` | Za modele >500k DOF preporučuje se ručna podjela po `pid`-u kako svi rankovi ne bi držali cijelu mrežu u RAM-u prije podjele |
| **Numeracija DOF-ova** | `ops.numberer('ParallelRCM')` ili `ops.numberer('ParallelPlain')` | Obavezna paralelna numeracija kod `np > 1` |
| **Ograničenja (BC/MP)** | `ops.constraints('Transformation')`, `'Penalty'` ili `'Auto'` | `AutoConstraintHandler` sinkronizira penalty faktor preko `MPI_Allreduce` |
| **Kontrola pomaka (pushover/ciklički)** | `ops.integrator('ParallelDisplacementControl', node, dof, dU)` | Paralelna naredba u `_PARALLEL_INTERPRETERS` (OpenSeesMP/OpenSeesPy-MP) koja interno instancira C++ klasu `DistributedDisplacementControl`; naziv naredbe `'DistributedDisplacementControl'` ne postoji u interpreteru |
| **Snimanje (`.mpco` / recorderi)** | `ops.recorder('mpco', f'out.part-{pid}.mpco', ...)` | **Važno:** u MP modu svaki rank mora pisati u svoju datoteku (`f"...{pid}..."`) kako se procesi ne bi međusobno pregazili na BeeGFS-u |

> **Ograničenje `ops.eigen()`:** OpenSeesPy-MP nema ugrađeni paralelni ARPACK eigensolver. Modalnu analizu pokretati na 1 procesu ili putem vanjskog solvera (`PythonSparse`).

---

## 5. Izgradnja i ažuriranje na Padobranu

### Prva izgradnja (ili ponovna izgradnja nakon ažuriranja koda)

```bash
# Na Padobranu (padobran.srce.hr):
cd ~
git clone https://github.com/mgrubisic/OpenSees-Master.git
cd OpenSees-Master
bash hpc/build_padobran_mp.sh
```

Nakon kasnijeg ažuriranja repozitorija (ovisnosti u `~/opt/opensees-mp-deps/` već postoje pa se preskaču, a rekompilira se samo `OpenSeesPy`):

```bash
cd ~/OpenSees-Master
git pull --ff-only
bash hpc/build_padobran_mp.sh
```

Korisne varijable okruženja za `hpc/build_padobran_mp.sh`:
- `JOBS=12` — broj paralelnih prevoditeljskih zadataka (zadano `8` na pristupnom čvoru).
- `CLEAN_OPENSEES=1` — potpuni čisti rebuild direktorija `build-padobran-mp`.
- `REBUILD_DEPS=1` — ponovna izgradnja METIS 5 / MUMPS / Eigen.
- `DEPS_DIR=...` — lokacija ovisnosti (zadano `$HOME/opt/opensees-mp-deps`).
- `VENV_DIR=...` — lokacija virtualnog okruženja (zadano `$HOME/venvs/opensees-mp`).

---

## 6. Kako optimalno pokretati poslove na 64 / 128 jezgri (AMD EPYC 7713)

Vidi gotov predložak u [`hpc/run_padobran_mp.pbs`](run_padobran_mp.pbs).

### Preporučene kombinacije `MPI rankovi × OpenMP/BLAS niti`

Budući da `MumpsParallelSOE` u OpenSeesu skuplja/šalje RHS i rješenje kroz rank 0 (`for` petljom), a EPYC 7713 ima **L3 cache čiplete od po 8 jezgri**:

| Tip analize i veličina modela | Preporučena konfiguracija (64 jezgre) | Preporučena konfiguracija (128 jezgri) | Zašto |
|---|---|---|---|
| **Implicitna (`Mumps`), 50k–300k DOF** | **8 MPI × 8 OMP** ili **16 MPI × 4 OMP** (`--map-by ppr:1:l3cache:PE=8` / `PE=4`) | — (64 jezgre je dovoljno) | Izbjegava usitnjavanje MUMPS particija i P0 komunikaciju, puni svih 64 jezgri preko OpenMP + Zen OpenBLAS |
| **Implicitna (`Mumps`), 300k–2M+ DOF** | **16 MPI × 4 OMP** ili **32 MPI × 2 OMP** ili **64 MPI × 1 OMP** | **32 MPI × 4 OMP** ili **64 MPI × 2 OMP** | Dijeli memoriju LU faktora i nelinearno ažuriranje elemenata; za >400 GB RAM koristiti `-q bigmem` |
| **Eksplicitna (`MPIDiagonal` + `ExplicitDifference` / `ExplicitBathe`)** | **64 MPI × 1 OMP** (`OMP_NUM_THREADS=1`) | **128 MPI × 1 OMP** (`OMP_NUM_THREADS=1`) | Nema globalne faktorizacije ni P0 uskog grla; svaka jezgra radi svoj poddomen gotovo linearno |

> **Pravilo za niti:** uvijek postaviti `OMP_NUM_THREADS=$THREADS` i `OPENBLAS_NUM_THREADS=$THREADS` tako da `MPI_RANKS × THREADS == NCPUS`. Nikada ne ostavljati `OMP_NUM_THREADS` nepostavljeno uz `mpirun -np 64` (inače 64 procesa × 64 niti = 4096 dretvi i katastrofalno usporavanje!).
>
> **Važno za OpenMPI na Padobranu (`--map-by slot`):** računalni čvorovi imaju 2 NUMA čvora (`node0`: 0–63, `node1`: 64–127), a kada OpenPBS dodijeli 64 jezgre na djelomično zauzetom čvoru, raspodjela zna biti neujednačena (npr. 48 na `node0` + 16 na `node1`). Zadani OpenMPI `--map-by numa` tada pokuša rasporediti 32+32 ranka i odbije bindanje. Zbog toga `hpc/run_padobran_mp.pbs` eksplicitno koristi `--map-by slot --bind-to core` (za čisti MPI) odnosno `--map-by slot:PE=${OMP_NT} --bind-to core` (za hibridni MPI+OpenMP).

---

## 7. Sinkronizacija lokalnog repozitorija, GitHuba i Padobrana

1. **Lokalno (Windows `C:\Github\OpenSees-Master`) → GitHub (`mgrubisic/OpenSees-Master`):**
   - Raditi čiste commitove na `master` i gurati s `git push origin master`.
   - Za buduće usklađivanje s `upstream` (`OpenSees/OpenSees`):
     - `hpc/` mapa ne postoji u upstreamu → **nula konflikata**.
     - Izmjene u `CMakeLists.txt` i 3 `.cpp` datoteke su minimalne i jasno grupirane (kod konflikta zadržati `OPS_PARALLEL_PYTHON` blok i 3 C++ popravka).
   - `sync_opensees_master.bat` nastavlja raditi normalno jer prati `origin/master` s `--ff-only`.
2. **GitHub → Padobran:**
   - Na Padobranu držati čisti klon `~/OpenSees-Master` bez lokalnih izmjena u praćenim datotekama; ažuriranje je uvijek samo `git pull --ff-only && bash hpc/build_padobran_mp.sh`.
3. **TestPyPI / PyPI izdanja (`v*` tagovi):**
   - `OPS_PARALLEL_PYTHON` je zadano `OFF`, pa `.github/workflows/build_test.yml` nastavlja graditi identičnih 10 wheelova (Windows + Linux, Python 3.11–3.15) bez ikakvih promjena.

---

## 8. Rezultati verifikacije i benchmarka na Padobranu

Verificirano PBS poslom **`168047.admin`** (`hpc/bench_padobran_64.pbs`, 9. prosinca 2026.) na računalnom čvoru **`node016.padobran`** (`AMD EPYC 7713`, `select=1:ncpus=64:mem=240GB`, `Cpus_allowed: 0-47,64,97-111`, 64 fizičke jezgre).

### 8.1 Eksplicitna 3D analiza (`MPIDiagonal`, 217,107 DOF, 65,536 `stdBrick` elemenata)

| Integrator | Konfiguracija | `build` | Ukupno vrijeme | Brzina po koraku* | Ubrzanje / korak | Aktivne jezgre (`/proc/stat`) | `uz(tip)` [m] |
|---|---|---:|---:|---:|---:|---|---:|
| `ExplicitDifference` | `1 MPI × 1 OMP` | `0.789 s` | `41.617 s` (50 koraka) | `832.3 ms` | `1.0×` | 1/64 | `-1.85909598e-10` |
| `ExplicitDifference` | `16 MPI × 1 OMP` | `0.056 s` | `7.991 s` (50 koraka) | — | — | **16/64** (`100.0%`) | `-1.85909598e-10` |
| `ExplicitDifference` | `64 MPI × 1 OMP` | **`0.014 s`** (`56.4×`) | `6.425 s` (50) / `12.651 s` (400) | **`17.79 ms`** | **`46.8×`** | **64/64** (`99.9%–100.0%`, prosj. `100.0%`) | `-1.85909598e-10` |
| `ExplicitBathe` | `1 MPI × 1 OMP` | `0.784 s` | `40.211 s` (30 koraka) | `1340.4 ms` | `1.0×` | 1/64 | `-6.58450760e-11` |
| `ExplicitBathe` | `64 MPI × 1 OMP` | **`0.014 s`** (`56.0×`) | `6.348 s` (30) / `14.305 s` (300) | **`29.47 ms`** | **`45.5×`** | **64/64** (`100.0%`, sve jezgre) | `-6.58450760e-11` |

*\*Brzina po koraku na 64 jezgre izračunata je iz razlike dugog i kratkog pokretanja (`Δt / Δkoraka`), čime je odvojena jednokratna `domainChanged`/`MPIDiagonal::setSize` inicijalizacija (~5.5 s na 64 ranka).*

### 8.2 Implicitna 3D analiza (`Mumps` + METIS 5 `-ICNTL7 5` + OpenMP + Zen OpenBLAS, 85,995 DOF, 3 koraka)

| Konfiguracija (64 jezgre) | `build` | `solve (3×)` | Ubrzanje | Iskorištenost svih 64 jezgri (`/proc/stat`) | `uz(tip)` [m] |
|---|---:|---:|---:|---|---:|
| `1 MPI × 1 OMP` (referenca) | `0.251 s` | `17.959 s` | `1.00×` | 1/64 | `-6.16308685e-04` |
| `8 MPI × 8 OMP` | `0.027 s` | `4.145 s` | `4.33×` | **64/64 aktivne** (8 MPI na `96.9%`, 56 OMP niti `28%–43%`, prosj. `44.2%`) | `-6.16308685e-04` |
| `16 MPI × 4 OMP` | `0.015 s` | `4.089 s` | `4.39×` | **64/64 aktivne** (16 MPI na `99.4%`, 48 OMP niti `43%–52%`, prosj. `60.4%`) | `-6.16308685e-04` |
| **`32 MPI × 2 OMP`** | `0.008 s` | **`3.912 s`** | **`4.59×`** | **64/64 aktivne** (32 MPI na `99.4%`, 32 OMP niti `36%–50%`, prosj. `72.8%`) | `-6.16308685e-04` |
| `64 MPI × 1 OMP` | `0.005 s` | `4.676 s` | `3.84×` | **64/64 aktivne** (`95.5%–99.6%`, prosj. `99.3%`) | `-6.16308685e-04` |

- **Numerička točnost:** pomak na vrhu konzole `uz(tip)` poklapa se u **svih 9 značajnih znamenki** između 1, 8×8, 16×4, 32×2 i 64×1 procesa, kao i između ručne podjele i `ops.partition()` (METIS 5).
- **Zaključak za implicitni MUMPS:** hibridni način (`32×2`, `16×4`, `8×8`) koristi svih 64 jezgri putem OpenMP + Zen OpenBLAS dretvi i brži je od čistog `64×1` jer smanjuje komunikaciju i MUMPS P0 usko grlo (na još većim 3D modelima od 300k–1M+ DOF ubrzanje i iskorištenost OpenMP dretvi dodatno rastu).
