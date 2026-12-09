# OpenSeesPy-MP na superračunalu Supek (Srce, HPE Cray EX2500)

Trajna tehnička dokumentacija za izgradnju, održavanje i pokretanje paralelnog **OpenSeesPy (MP)** na superračunalu **Supek** (`login-cpu.hpc.srce.hr`) iz repozitorija `mgrubisic/OpenSees-Master`.

---

## 1. Verificirana arhitektura i moduli na Supeku

Podaci prikupljeni izravnim uvidom na Supeku (prosinac 2026.):

| Svojstvo | Vrijednost |
|---|---|
| **Sustav** | **HPE Cray EX2500** (*bare-metal* bladeovi s izravnim vodenim hlađenjem — DLC) |
| **Operacijski sustav** | Red Hat Enterprise Linux 8.10 (Ootpa), kernel `4.18.0`, `glibc 2.28` |
| **CPU radni čvorovi** (`52` čvora) | **2 × AMD EPYC 7763** (64-Core, Zen 3 / `znver3`, osnovni takt **2.45 GHz** / boost 3.5 GHz, 256 MB L3/socket, **128 fizičkih jezgri / 256 SMT niti**, 8 NUMA čvorova / NPS4), **256 GB RAM** (~241 GiB dostupno) |
| **Bigmem čvorovi** (`2` čvora) | **2 × AMD EPYC 7763** (128 fizičkih jezgri), **4096 GB (4 TB) RAM**, 1.92 TB lokalni NVMe |
| **Međučvorna mreža** | **HPE Cray Slingshot 200 Gbps** (Dragonfly topologija, `libfabric` / OFI) — omogućuje učinkovito **višečvorno MPI skaliranje (>128 jezgri)** |
| **Spremište** | **HPE ClusterStor E1000** (`/lustre`, NVMe flash preko Slingshota), lokalni `/scratch` (NVMe) i zajednička arhiva **Štampar** (`/storage`, 2 PB, dostupna s pristupnih čvorova Supeka i Padobrana) |
| **Upravljanje poslovima** | **OpenPBS** (`qsub`, `qstat`, `pbsnodes`) + **Cray PALS** (`mpiexec`), projekt `-P NR-2026-09-014` |
| **Redovi (queues)** | `cpu` (do 168 h), `cpu-test` (do 1 h, max 256 jezgri / 500 GB), `cpu-single` (1 jezgra, do 168 h), `bigmem` (do 168 h, 4 TB RAM) |

### Verificirani HPE Cray i sistemski moduli na Supeku

| Modul | Verzija / detalji | Uloga u OpenSeesPy-MP buildu |
|---|---|---|
| `PrgEnv-gnu/8.5.0` + `module swap gcc-native/11.2 gcc-native/12.2` | **GCC / G++ / GFortran 12.2.1** + Cray omotači (`cc`, `CC`, `ftn`) | Prevoditelj s `-O3 -march=znver3` i automatskim Cray linkanjem |
| `craype-x86-milan` | Ciljna arhitektura AMD Milan (Zen 3) | Obavezan za kompatibilnost s `cray-libsci/24.03.0` i Milan optimizacije |
| `cray-mpich/8.1.26` + `craype-network-ofi` + `libfabric/1.20.1` | **Cray MPICH 8.1.26** preko Slingshot `libfabric` | Nativni MPI preko 200 Gbps Slingshot mreže |
| `cray-libsci/24.03.0` | `libsci_gnu_mp.so` + `libsci_gnu_mpi_mp.so` | AMD Milan-optimizirani OpenMP BLAS, LAPACK i ScaLAPACK (`libgomp`) |
| `cray-hdf5/1.14.3.5` | **HDF5 1.14.3.5** (GNU 12.2) | Nativna podrška za `_HDF5`, `_H5DRM` i `MPCORecorder` (`.mpco`) |
| `cray-pals/1.2.12` | Cray PALS `mpiexec` | Pokretanje MPI poslova preko 1 ili više čvorova (`--ppn`, `--depth`, `--cpu-bind depth`) |
| `libs/tcl/8.6.13-gnu` | Tcl 8.6.13 | Sistemski Tcl za CMake (`FindTCL`) |
| `utils/python/3.12.2` | Python 3.12.2 (`/apps/utils/python/3.12.2`) | Python okruženje za `~/venvs/opensees-mp` |

### Lokalno izgrađene ovisnosti (`~/opt/opensees-mp-deps/`)

Skripta [`hpc/build_supek_mp.sh`](build_supek_mp.sh) jednom gradi i sprema u `~/opt/opensees-mp-deps/`:
1. **Eigen 3.4.0** (`$DEPS_DIR/eigen`) — samo zaglavlja.
2. **METIS 5.1.0** (`$DEPS_DIR/metis`) — **32-bitni `idx_t`** (`-O3 -march=znver3 -fPIC`), nužan za `ops.partition()` i MUMPS `ICNTL(7)=5`.
3. **MUMPS 5.5.1** (`$DEPS_DIR/mumps`, iz `OpenSees/mumps` s zakrpom za samostalni `-Dmetis=ON`) — građen s **Cray MPICH + OpenMP + METIS 5 + Cray LibSci Milan**.

---

## 2. Tri važne specifičnosti Supeka (Cray PE / PALS)

1. **`cc` omotač i `gcc-native/12.2`:** Učitavanje `gcc-native/12.2` stavlja `/opt/rh/gcc-toolset-12/root/usr/bin` ispred Cray direktorija pa goli `cc` zasjenjuje Crayov `cc`. `hpc/build_supek_mp.sh` zato dinamički koristi `$(dirname "$(which CC)")/cc`, `CC` i `ftn` uz `CRAYPE_LINK_TYPE=dynamic`.
2. **Cray PALS `mpiexec` i Python `venv` symlink:** Cray PALS `mpiexec` poziva `realpath()` na putanju izvršne datoteke prije pokretanja, čime se symlink `~/venvs/opensees-mp/bin/python` razrješava u `/apps/utils/python/3.12.2/bin/python3` pa Python ne pronalazi `pyvenv.cfg`! Zato `hpc/run_supek_mp.pbs` i `hpc/bench_supek_mp.pbs` eksplicitno izvoze `PYTHONPATH` na `site-packages` iz `~/venvs/opensees-mp`.
3. **SMT=2 i `:mpiprocs=` u OpenPBS-u:** Računalni čvorovi Supeka imaju uključen SMT=2 (`0–127` fizičke jezgre, `128–255` SMT niti). U `#PBS -l select=...` uvijek zadajte `:mpiprocs=<PPN>:ompthreads=<OMP_NT>` (a za više čvorova dodajte `-l place=scatter`), čime Cray PALS `mpiexec --ppn <PPN> --depth <OMP_NT> --cpu-bind depth` pouzdano veže svaki rank na vlastite fizičke jezgre.

---

## 3. Izgradnja i ažuriranje na Supeku

```bash
# Prva izgradnja na Supeku (login-cpu.hpc.srce.hr):
cd ~
git clone https://github.com/mgrubisic/OpenSees-Master.git
cd OpenSees-Master
bash hpc/build_supek_mp.sh

# Kasnije ažuriranje nakon git pull (ovisnosti u ~/opt/opensees-mp-deps/ se preskaču):
cd ~/OpenSees-Master
git pull --ff-only
bash hpc/build_supek_mp.sh
```

> **Važno:** `~/venvs/opensees-mp` izgrađen na Padobranu (OpenMPI + OpenBLAS) **nije binarno prenosiv** na Supek (Cray MPICH + Cray LibSci + Slingshot `libfabric`). Svaki klaster ima vlastiti `~/venvs/opensees-mp`, dok je izvorni repozitorij `OpenSees-Master` identičan na oba sustava.

---

## 4. Pokretanje poslova na Supeku (1 čvor, više čvorova, `bigmem`)

Gotov predložak nalazi se u [`hpc/run_supek_mp.pbs`](run_supek_mp.pbs):

```bash
# 1) Jedan puni čvor (128 jezgri = 32 MPI × 4 OpenMP, implicitni MUMPS):
qsub -l select=1:ncpus=128:mpiprocs=32:ompthreads=4:mem=230gb \
     -v SCRIPT=moj_model.py,MPI_NP=32,PPN=32,OMP_NT=4 hpc/run_supek_mp.pbs

# 2) Jedan puni socket (64 jezgre = 32 MPI × 2 OpenMP ili 16 MPI × 4 OpenMP):
qsub -l select=1:ncpus=64:mpiprocs=32:ompthreads=2:mem=120gb \
     -v SCRIPT=moj_model.py,MPI_NP=32,PPN=32,OMP_NT=2 hpc/run_supek_mp.pbs

# 3) Eksplicitna analiza (MPIDiagonal + ExplicitBathe/ExplicitDifference) na 128 jezgri:
qsub -l select=1:ncpus=128:mpiprocs=128:ompthreads=1:mem=230gb \
     -v SCRIPT=moj_eksplicitni.py,MPI_NP=128,PPN=128,OMP_NT=1 hpc/run_supek_mp.pbs

# 4) Višečvorni posao preko Slingshota 200 Gbps (2 čvora = 256 jezgri):
qsub -l select=2:ncpus=128:mpiprocs=128:ompthreads=1:mem=230gb -l place=scatter \
     -v SCRIPT=veliki_eksplicitni.py,MPI_NP=256,PPN=128,OMP_NT=1 hpc/run_supek_mp.pbs

# 5) Ogromni 3D implicitni model na bigmem čvoru (4 TB RAM, 128 jezgri):
qsub -q bigmem -l select=1:ncpus=128:mpiprocs=32:ompthreads=4:mem=3800gb \
     -v SCRIPT=ogromni_mumps.py,MPI_NP=32,PPN=32,OMP_NT=4 hpc/run_supek_mp.pbs
```

> **Savjet za zauzeće RAM-a na Supeku:** Standardni CPU čvorovi imaju ~241 GB RAM, pa na dijeljenim čvorovima RAM često bude usko grlo prije CPU-a. Tražite samo onoliko `mem=...` koliko modelu stvarno treba (ili za modele >230 GB koristite 2+ čvora preko Slingshota odnosno `bigmem`).
>
> **Snimanje rezultata (`MPCORecorder` / STKO):** Za detaljne upute za paralelni `ops.recorder("mpco", f"out.part-{pid}.mpco", ..., "-sync")`, opciju `-T dt`/`-T nsteps` i izmjereni I/O utjecaj na `/lustre`, vidi [`hpc/MPCO_PARALLEL.md`](MPCO_PARALLEL.md).

---

## 5. Rezultati verifikacije i benchmarka na Supeku (i usporedba s Padobranom)

Verificirano 9. prosinca 2026. s tri PBS posla (`Exit_status = 0` na svima):
- **`2250082`** (`cpu-test`, računalni čvor `x8000c1s3b0n0`, 32 fizičke jezgre)
- **`2250089`** (`cpu-test`, `place=scatter`, **2 odvojena računalna čvora** `x8000c0s1b1n1` + `x8000c0s5b1n1` preko **Cray Slingshot 200 Gbps**)
- **`2250090`** (`login-cpu`, puni 64-jezgreni `AMD EPYC 7763` socket, `NUMA 0–3: 4×16 jezgri`)

### 5.1 Implicitna 3D analiza (`Mumps` + METIS 5 `-ICNTL7 5` + OpenMP + Cray LibSci Milan, 85,995 DOF, 3 koraka)

| Konfiguracija | **Padobran** (`EPYC 7713` + OpenBLAS) | **Supek** (`EPYC 7763` + Cray LibSci) | Ubrzanje na Supeku | Prednost Supeka | `uz(tip)` [m] |
|---|---:|---:|---:|---:|---:|
| `1 MPI × 1 OMP` (referenca) | `17.959 s` | **`14.928 s`** | `1.00×` | **+20.3%** | `-6.16308685e-04` |
| `8 MPI × 8 OMP` (64 jezgre) | `4.145 s` | **`3.891 s`** | `3.84×` | **+6.5%** | `-6.16308685e-04` |
| `16 MPI × 4 OMP` (64 jezgre) | `4.089 s` | **`2.790 s`** | `5.35×` | **+46.6%** | `-6.16308685e-04` |
| **`32 MPI × 2 OMP` (64 jezgre)** | **`3.912 s`** | **`2.728 s`** | **`5.47×`** | **+43.4%** | `-6.16308685e-04` |
| `64 MPI × 1 OMP` (64 jezgre) | `4.676 s` | **`3.280 s`** | `4.55×` | **+42.6%** | `-6.16308685e-04` |
| *`32 MPI × 1 OMP` (`x8000c1s3b0n0`, 32 jezgre)* | — | **`3.148 s`** *(32/32 na `100.0%`)* | **`5.64×`** *(vs `17.757 s`)* | *Brže nego 64 jezgre na Padobranu* | `-6.16308685e-04` |

### 5.2 Eksplicitna 3D analiza (`MPIDiagonal`, 217,107 DOF, 65,536 `stdBrick` elemenata)

| Integrator | Konfiguracija | **Padobran** (brzina/korak) | **Supek** (brzina/korak) | Ubrzanje / korak (Supek) | `uz(tip)` [m] |
|---|---|---:|---:|---:|---:|
| `ExplicitDifference` | `1 MPI × 1 OMP` | `832.3 ms` | **`699.4 ms`** (+19%) | `1.0×` | `-1.85909598e-10` |
| `ExplicitDifference` | `32 MPI × 1 OMP` (`x8000c1s3b0n0`) | — | **`54.81 ms`** *(32/32 na `100.0%`)* | `16.7×` | `-1.85909598e-10` |
| `ExplicitDifference` | **`64 MPI × 1 OMP`** | `17.79 ms` (`46.8×`) | **`15.83 ms`** (+12%) | **`44.2×`** (`bound_unique=64`) | `-1.85909598e-10` |
| `ExplicitBathe` | `1 MPI × 1 OMP` | `1340.4 ms` | **`1226.4 ms`** (+9%) | `1.0×` | `-6.58450760e-11` |
| `ExplicitBathe` | `32 MPI × 1 OMP` (`x8000c1s3b0n0`) | — | **`72.79 ms`** *(32/32 na `100.0%`)* | `18.7×` | `-6.58450760e-11` |
| `ExplicitBathe` | **`64 MPI × 1 OMP`** | `14.305 s` (300 koraka) | **`12.187 s`** (300 koraka, +17%) | `bound_unique=64` | `-6.58450760e-11` |

### 5.3 Višečvorna Cray Slingshot 200 Gbps verifikacija (`2250089`, 2 odvojena čvora)

Izvršeno na čvorovima `x8000c0s1b1n1` (rankovi `0–7`) i `x8000c0s5b1n1` (rankovi `8–15`) preko `place=scatter`:
- **Eksplicitni `ExplicitBathe` (`16 MPI × 1 OMP`, 56,355 DOF, 50 koraka):** `1.826 s`, `uz(tip) = -1.78925760e-10 m`.
- **Implicitni `Mumps` + `METIS 5 ops.partition()` + `ParallelDisplacementControl` (`8 MPI × 2 OMP`, 28,611 DOF, 2 koraka):** `1.499 s`, `uz(tip) = -2.00000000e-04 m`.
- **Numerička točnost:** svi rezultati na Supeku poklapaju se s Padobranom i serijskom referencom u **svih 9 značajnih znamenki**.
