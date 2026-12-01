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
