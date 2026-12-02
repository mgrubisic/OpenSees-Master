# Build OpenSeesPy za Windows: odluke i održavanje

Datoteka workflowa: `.github/workflows/build_test.yml` (postoji samo u ovom forku, pokreće se ručno).

## Polazno stanje koje radi (1. 12. 2026.)

| Stavka | Vrijednost |
|---|---|
| Commit u forku (workflow) | `365df6a` |
| Zadnji commit iz OpenSees/OpenSees | `c5a200a4` |
| Uspješno pokretanje | https://github.com/mgrubisic/OpenSees-Master/actions/runs/46611133436 |
| Python (provjereno) | 3.12.10, 3.13.17, 3.14.10, 3.15.2 |
| MUMPS | nije fiksiran; HEAD pri pisanju bilješki: `ec5f340` |

## Izvorna pogreška

`Generator Visual Studio 17 2022 could not find any instance of Visual Studio.`
`windows-latest` je prešao na Visual Studio 18 2026, a workflow je tražio VS 2022.

## Odluke i razlozi

| Odluka | Razlog |
|---|---|
| `runs-on: windows-2022` umjesto `windows-latest` | `-latest` se s vremenom mijenja |
| Intel oneAPI 2024.1 (MKL, MPI, Fortran) | `CMakeLists.txt` traži Fortran; verzija preuzeta iz `build_cmake.yml` |
| MUMPS iz `OpenSees/mumps` | kao u `build_cmake.yml` |
| Ninja i Conanova toolchain datoteka | kao u `build_cmake.yml` |
| Radna mapa `${{ github.workspace }}\.github\workflows` | upisana putanja `D:\a\OpenSees\OpenSees` ne vrijedi u forku |
| Gradi se samo cilj `OpenSeesPy` | `OpenSees.exe` nije potreban ovom workflowu |
| `build_cmake.yml` nije mijenjan | datoteka iz izvornog projekta; izbjegavaju se konflikti |

Instalacija Intelovih alata automatski prihvaća Intelovu licencu (`--eula=accept`).

## Verzije Pythona

- Modul `.pyd` vrijedi samo za onu glavnu i sporednu verziju s kojom je kompiliran (npr. 3.12). Ne koristi se Pythonov Stable ABI.
- Verzije određuje `strategy.matrix.python-version` (3.12, 3.13, 3.14, 3.15). Svaka verzija ima zaseban posao i artefakt `openseespy-windows-py<verzija>`.
- Nova verzija dodaje se u taj popis. Podržava li je i kod, pokazuje tek pokretanje.
- `CMakeLists.txt` ne zadaje verziju Pythona, pa workflow zadaje `Python_EXECUTABLE` i `Python3_EXECUTABLE`.
- Korak provjere traži odgovarajući `python3XX.dll`, uvozi modul i pokreće testni primjer.
- Free-threaded izdanja (npr. 3.15t) nisu obuhvaćena.
- Pokretanje #4 (1. 12. 2026.) prošlo je za sve četiri verzije, za svaku s uvozom modula i primjerom `example_variable_analysis.py`. Testovi iz mape `tests/` nisu pokretani.
- Prethodni workflow s jednom verzijom (3.11.9, commit `891e857`) također je prošao: https://github.com/mgrubisic/OpenSees-Master/actions/runs/46606999674

## Trajna objava (GitHub Releases)

- Artefakti iz Actions brišu se nakon isteka roka čuvanja (zadano 90 dana). Trajne datoteke nalaze se na https://github.com/mgrubisic/OpenSees-Master/releases
- Posao `release` pokreće se samo ako prođu sve verzije Pythona. Svako uspješno pokretanje javno objavljuje novo izdanje s oznakom `openseespy-win-<broj pokretanja>-<pokušaj>`.
- Svaki `openseespy-windows-py<verzija>.zip` sadrži `opensees.pyd`, `libiomp5md.dll` i `COPYRIGHT`.
- Stalna poveznica na zadnje izdanje (primjer za 3.12): https://github.com/mgrubisic/OpenSees-Master/releases/latest/download/openseespy-windows-py3.12.zip
- Binarne datoteke ne spremaju se u povijest Gita.
- Samo posao `release` ima dozvolu `contents: write`.
- Prije distribucije provjeriti uvjete iz datoteke `COPYRIGHT` i Intelove uvjete za `libiomp5md.dll` i MKL.
- Ako padne samo posao `release`, provjeriti dozvole za `GITHUB_TOKEN` i zapisnik naredbe `gh release create`.

## Sinkronizacija s izvornim repozitorijem

1. **Sync fork → Update branch.** Nikada ne birati **Discard commits**: briše vlastite commitove, uključujući ovaj popravak.
2. Ručno pokrenuti **Actions → Build OpenSeesPy Windows → Run workflow**. Sinkronizacija ga ne pokreće sama.
3. Ako padne, pogledati što se promijenilo u datotekama o kojima ovisi:

       git remote add upstream https://github.com/OpenSees/OpenSees.git   # samo prvi put
       git fetch upstream
       git diff c5a200a4 upstream/master -- .github/workflows/build_cmake.yml .github/workflows/install_fortran.bat CMakeLists.txt conanfile.py SRC/system_of_eqn/eigenSOE/sparsePython/CMakeLists.txt EXAMPLES/ExamplePython/example_variable_analysis.py

Nakon svakog uspješnog usklađivanja ažurirati tablicu s polaznim stanjem.

## Ako nešto padne

| Korak ili simptom | Gdje tražiti |
|---|---|
| Posao se ne pokreće ili nema runnera | je li `windows-2022` još dostupan: https://github.com/actions/runner-images |
| Microsoft Visual Studio | VS verzija na runneru i `ilammy/msvc-dev-cmd` |
| Intel oneAPI | Intelovi URL-ovi i `install_fortran.bat`; usporediti s `build_cmake.yml` |
| MUMPS | promjene u `OpenSees/mumps`; po potrebi `git checkout` na commit koji radi |
| Conan | nove verzije Conana (nije fiksiran) i paketa u `conanfile.py` |
| CMake / kompiliranje | usporediti `cmake` argumente s Windows poslom u `build_cmake.yml` |
| `OpenSeesPy.dll` ne postoji | je li upstream promijenio ime cilja ili izlazne datoteke |
| Kopiranje `libiomp5md.dll` | putanja sadrži `2024.1`; mijenja se s verzijom oneAPI-ja |
| Uvoz modula u Pythonu | verzija Pythona pri kompiliranju (`Found Python` u zapisniku) |

Pravilo: ako upstream popravi ili nadogradi Windows posao u `build_cmake.yml`, prenijeti iste promjene u `build_test.yml`.

## Wheelovi, Linux i TestPyPI (2. 12. 2026.)

- Workflow se zove **Build OpenSeesPy**. Python 3.11 – 3.15 na Windowsu i Linuxu.
- `pkg/` sadrži paket `openseespy-grit` (verzija 3.8.5, `requires-python >=3.11,<3.16`). Uvoz: `import openseespy.opensees as ops`. Binarne datoteke (`opensees.pyd`/`.so`, `libiomp5md.dll`) i `COPYRIGHT` kopira CI; nisu u Gitu.
- `pkg/setup.py` označava distribuciju kao binarnu, pa wheel dobiva oznaku `cp3XX-cp3XX-<platforma>`.
- `OPS_VERSION` u `SRC/OPS_Globals.h` je `3.8.5-grit`; verzija paketa mora ostati u obliku PEP 440 (bez `-grit`).
- Linux: kontejner `quay.io/pypa/manylinux_2_28_x86_64`, Python iz `/opt/python/cp3XX-cp3XX`, `auditwheel repair --plat manylinux_2_28_x86_64`. manylinux Python nema `libpython`, pa se CMakeu zadaju `Python_FOUND=TRUE`, `Python_INCLUDE_DIRS` i prazan `Python_LIBRARIES` (preskače se `find_package(Python)`).
- Objava na TestPyPI: samo pri oznaci `v*` (posao `publish`, okruženje `testpypi`, Trusted Publishing). Ručno pokretanje ne objavljuje. Moraju postojati točno 10 wheelova verzije iz oznake.
- Na TestPyPI je potreban (pending) publisher: projekt `openseespy-grit`, vlasnik `mgrubisic`, repozitorij `OpenSees-Master`, workflow `build_test.yml`, okruženje `testpypi`.
- Verzija paketa dolazi iz oznake: `v3.8.6` daje verziju `3.8.6` (mora biti PEP 440, npr. bez `-grit`). Ručno pokretanje daje `<zadnja oznaka>.dev<broj pokretanja>` i ne objavljuje. Ista verzija ne može se ponovno učitati na TestPyPI, pa svako izdanje treba novu oznaku. `OPS_VERSION` u `SRC/OPS_Globals.h` mijenja se ručno.
- Oznaku ne stavljati na commit s `[skip ci]` u poruci jer se workflow tada možda neće pokrenuti.
- Datum builda: posao `meta` određuje jedan datum (UTC) za cijeli run i šalje ga kao `OPENSEESPY_BUILD_DATE` u izradu wheelova. `pkg/setup.py` ga upisuje u kratki opis paketa, u README (oznaka `@BUILD_DATE@`) i u `openseespy/_build_info.py` (`openseespy.__build_date__`). Datum je i u naslovu i opisu GitHub Releasea.
- Dokumentacija: https://opensees.grit.hr (u `project.urls`, README-u, opisu paketa i bilješkama izdanja).
- Opis paketa na (Test)PyPI (`pkg/README.md`, kratki opis u `pkg/setup.py`) piše se isključivo na engleskom.
- GitHub Release: kod oznake `v*` koristi postojeću oznaku (naslov `openseespy-grit <verzija> (build <datum>)`) i prilaže ZIP-ove i svih 10 wheelova. Kod ručnog pokretanja stvara oznaku `openseespy-win-<broj>-<pokušaj>`. GitHub tokenu workflowa odbija (HTTP 403) stvaranje oznake na commitu koji više nije vrh mastera, pa ručno pokrenut Release padne ako se master pomakne tijekom runa.
- MUMPS: izvorna arhiva `MUMPS_5.5.1.tar.gz` čuva se u cacheu GitHub Actionsa (ključ `mumps-src-5.5.1-<sha256>`). Bez cachea preuzima se s adresa iz `mumps/cmake/libraries.json` (3 kruga pokušaja, provjera SHA256) i odmah sprema u cache. CMake za MUMPS dobiva `-Dlocal=<mapa>` i ne preuzima ništa. Uzrok: 2. 12. 2026. posao windows 3.13 pao je jer `opensees.berkeley.edu` i `mumps.enseeiht.fr` nisu odgovarali. Cache koji se ne koristi 7 dana GitHub briše; tada se arhiva ponovno preuzima.
- Ručno pokrenut run objavljuje GitHub Release kao prerelease (`--prerelease --latest=false`), pa zadnje izdanje (latest) ostaje zadnja oznaka `v*`.
