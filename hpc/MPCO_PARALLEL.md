# MPCORecorder u paralelnom OpenSeesPy-MP (STKO / Supek / Padobran)

Trajna tehnička dokumentacija i praktične upute za korištenje **MPCO recordera** (`ops.recorder("mpco", ...)`) u paralelnim analizama (`OpenSeesPy-MP` na Supeku i Padobranu) te za naknadnu obradu rezultata u **ASDEA STKO Post-Processoru**.

---

## 1. Kako `MPCORecorder` radi u paralelnom `OpenSeesPy-MP`

Oba naša HPC builda (**Supek** i **Padobran**) kompilirana su s nativnim **HDF5 1.14** (`_HDF5`), pa je `ops.recorder("mpco", ...)` ugrađen izravno bez potrebe za vanjskim dinamičkim učitavanjem HDF5-a.

Za razliku od **OpenSeesSP** (`_PARALLEL_PROCESSING`, gdje proces 0 šalje recorder ostalim procesima preko `sendSelf()`/`recvSelf()`), u **OpenSeesMP / OpenSeesPy-MP** (`_PARALLEL_INTERPRETERS`) svaki MPI rank samostalno izvršava Python skriptu i lokalno kreira svoj `MPCORecorder`. Iz toga proizlazi **5 ključnih pravila**.

---

## 2. Pet ključnih pravila za paralelni `MPCORecorder`

### Pravilo 1: Obavezno ručno dodaj `.part-{pid}.mpco` u naziv datoteke
U `SRC/recorder/MPCORecorder.cpp` automatsko umetanje `.part-<p_id>.` aktivira se samo kada je `send_self_count != 0` (tj. isključivo u OpenSeesSP). U OpenSeesPy-MP je `send_self_count == 0` na svim rankovima — ako svi procesi prime isti naziv `'rezultati.mpco'`, istovremeno će pozvati `H5Fcreate(..., H5F_ACC_TRUNC)` na **istu datoteku** i međusobno je oštetiti!

**Ispravan i 100% STKO-kompatibilan obrazac:**
```python
import openseespy.opensees as ops

pid = ops.getPID()
np_total = ops.getNP()

mpco_file = f"rezultati.part-{pid}.mpco" if np_total > 1 else "rezultati.mpco"
ops.recorder(
    "mpco", mpco_file,
    "-N", "displacement", "reactionForce",
    "-E", "stress", "strain",
    "-T", "dt", 0.01,        # ili "-T", "nsteps", 50 za eksplicitne analize!
    "-sync",                 # opcionalno: MPI sinkronizacija MODEL_STAGE kod faznih/erozijskih analiza
)
```
- **STKO Post-Processor:** kada sve particije `rezultati.part-0.mpco .. rezultati.part-(N-1).mpco` kopiraš u istu mapu, STKO ih automatski prepoznaje i spaja u jedinstven 3D prikaz modela (ako je model generiran u STKO pre-processoru, uz njih zadrži i `.mpco.cdata`).

### Pravilo 2: Kontrola učestalosti snimanja (`-T dt` / `-T nsteps`) zbog `H5Fflush()`
`MPCORecorder::record()` poziva **`H5Fflush(file_id, H5F_SCOPE_LOCAL)` na svakom snimljenom koraku** na svakom MPI ranku.
- **Implicitna MUMPS analiza:** jedan korak traje 0.5–10+ s, pa snimanje svakog koraka (`-T nsteps 1`) ima **praktički 0% usporenja** (<1–2%).
- **Eksplicitna analiza (`MPIDiagonal` + `ExplicitDifference` / `ExplicitBathe`):** korak na 64–128 jezgri traje samo ~15–30 ms. Snimanje svakog koraka (`-T nsteps 1`) **usporava analizu za +30% do +66%+** (i više na 64–128 rankova) te stvara goleme datoteke.
- **Rješenje:** u eksplicitnim analizama **uvijek** zadaj **`-T dt <interval>`** (npr. `0.005` s ili `0.01` s) ili **`-T nsteps <N>`** (npr. `20`–`500`). U preskočenim koracima `record()` se odmah vraća bez ikakvog HDF5/I/O troška pa je usporenje **~0%**.

### Pravilo 3: Oprez s regijom `-R <regionTag>` na praznim particijama
`MPCORecorder::writeModelNodes()` javlja grešku (`MPCORecorder Error: no nodes to write`) ako rank ima **0 čvorova** u zadanoj regiji `-R`.
- Ako koristiš `-R <regionTag>`, dodaj recorder samo na rankovima koji doista sadrže čvorove te regije (i u tom slučaju **nemoj** koristiti `-sync`, jer `-sync` zahtijeva da svi MPI rankovi sudjeluju u `MPI_Allreduce`), ili snimaj cijeli model bez `-R`.

### Pravilo 4: Sinkronizacija faza (`MODEL_STAGE[k]`) kod fazne gradnje i uklanjanja elemenata (`-sync`)
Ako model mijenja domenu tijekom analize (npr. fazna gradnja, naknadno dodavanje rubnih uvjeta ili uklanjanje/erozija elemenata `ops.remove('element', ...)` samo na nekim particijama), lokalni brojači `Domain::hasDomainChanged()` mogu se razići između rankova pa `.part-0.mpco` i `.part-1.mpco` dobiju različite oznake `MODEL_STAGE[k]`.

U naš repozitorij (`SRC/recorder/MPCORecorder.cpp`) dodana je **sigurna, eksplicitna opcija `-sync`** za `_PARALLEL_INTERPRETERS`:
- Kada zadaš **`"-sync"`** u `ops.recorder("mpco", ..., "-sync")`, `MPCORecorder` pri svakom snimanju radi `MPI_Allreduce` nad zastavicom promjene domene: čim **bilo koji** rank promijeni domenu, **svi** rankovi sinkronizirano prelaze na isti sljedeći `MODEL_STAGE[k+1]`.
- Zašto je `-sync` **opt-in** (opcionalan), a ne uvijek uključen?
  - Zato što u OpenSeesPy-MP možeš pokretati i **parametarske / IDA serije** (npr. 64 neovisna modela različite duljine na 64 ranka) ili `-R` recorder samo na dijelu rankova — bezuslovni `MPI_Allreduce` bi u takvim slučajevima uzrokovao **deadlock**!
  - Pravilom je dakle jednostavno:
    - **Jedinstveni particionirani 3D model** (svi rankovi imaju `mpco` recorder) + fazna gradnja / `remove` → dodaj **`"-sync"`**.
    - **Parametarska serija** (neovisni modeli po ranku) ili **`-R` samo na nekim rankovima** → **bez `"-sync"`**.
- Alternativa bez `-sync` u Python skripti: nakon bloka u kojem mijenjaš model na dijelu rankova, pozovi `ops.domainChange()` na **svim** rankovima.

### Pravilo 5: Zatvaranje datoteka i izbor spremišta
- Uvijek pozovi **`ops.wipe()`** na kraju Python skripte kako bi svi MPI rankovi uredno zatvorili HDF5 deskriptore.
- **Elementni rezultati (`-E stress`, `strain`, Gaussove točke)** zauzimaju višestruko više prostora od čvornih (`-N displacement`), pa snimaj samo veličine koje stvarno koristiš u STKO-u.
- **Spremište:**
  - **Supek:** piši izravno na `/lustre` (NVMe HPE ClusterStor E1000 preko 200 Gbps Slingshota); velike gotove rezultate arhiviraj na zajednički **Štampar** (`/storage/home/...`).
  - **Padobran:** za vrlo velike `.mpco` datoteke piši u `/beegfs-fast/scratch` pa ih po završetku posla prebaci u `$HOME` ili na Štampar (`/storage/home/...`).

---

## 3. Izmjereni utjecaj `MPCORecorder`-a na brzinu (Supek, `x8000c0s6b0n0`, `/lustre`)

Testirano 9. prosinca 2026. PBS poslom **`2250139`** (`cpu-test`, `AMD EPYC 7763`, `HPE ClusterStor E1000 /lustre`):

| Vrsta analize | Konfiguracija | Postavka `MPCORecorder`-a | Vrijeme (`solve`) | Usporenje |
|---|---|---|---:|---:|
| **Eksplicitna** (`109,395 DOF`, 32,768 `stdBrick`, 100 koraka) | `16 MPI × 1 OMP` | Bez recordera (referenca) | `4.685 s` | `0.0%` |
| **Eksplicitna** (`109,395 DOF`, 100 koraka) | `16 MPI × 1 OMP` | `-N displacement reactionForce`, **`-T nsteps 1`** | `6.046 s` | **+29.0%** (`193 MB`) |
| **Eksplicitna** (`109,395 DOF`, 100 koraka) | `16 MPI × 1 OMP` | `-N ... -E stress strain`, **`-T nsteps 1`** | `7.765 s` | **+65.7%** |
| **Eksplicitna** (`109,395 DOF`, 100 koraka) | `16 MPI × 1 OMP` | `-N ... -E stress strain`, **`-T nsteps 20`** | **`4.689 s`** | **+0.1%** |
| **Implicitna MUMPS** (`42,573 DOF`, 5 koraka) | `8 MPI × 2 OMP` | Bez recordera (referenca) | `2.752 s` | `0.0%` |
| **Implicitna MUMPS** (`42,573 DOF`, 5 koraka) | `8 MPI × 2 OMP` | `-N ... -E stress strain`, **`-T nsteps 1`** | **`2.614 s`** | **~0.0%** |

**Zaključak:** uz razuman `-T dt` / `-T nsteps` na eksplicitnim analizama i bilo koji `-T` na implicitnim MUMPS analizama, **`MPCORecorder` praktički ne usporava paralelnu analizu na Supeku**.

---

## 4. Brza post-obrada velikih `.mpco` rezultata (Razina 1: `mmap` · Razina 2: Parquet + Polars · Razina 3: Rust `mpco_fast`)

Za brzo čitanje, filtriranje, proračun međukatnih pomaka (IDR), baznih posmičnih sila, histereznih energija, *low-RAM* globalnih ovojnica i IDA/MSA statistika nad velikim `.part-*.mpco` datotekama i stotinama potresnih zapisa koristi module `opensees_stko.mpco`, `opensees_stko.mpco_polars` (`stko-mpco-export`) i nativni Rust ubrzivač `mpco_fast` (`hpc/build_mpco_fast.sh`).

Kompletna dokumentacija, primjeri koda, PBS/SLURM predlošci i izmjereni benchmark rezultati nalaze se u [`hpc/MPCO_FAST_POSTPROCESSING.md`](MPCO_FAST_POSTPROCESSING.md).
