# OpenSees-Master: Sistematizirani pregled `sendSelf` / `recvSelf`, `ObjectBroker` i DDM Sensitivity podrške

**Repozitorij:** `C:\Github\OpenSees-Master\SRC`  
**Datum revizije:** 17. prosinca 2026.  
**Obuhvat:** sve konkretne klase u 7 ključnih obitelji (`UniaxialMaterial`, `NDMaterial`, `SectionForceDeformation`, `Element`, `CrdTransf`, `BeamIntegration`, `Damping`) - ukupno **629 konkretnih klasa**, unakrsno provjereno protiv `FEM_ObjectBrokerAllClasses.cpp` i serijalizacije DDM povijesnih varijabli (`SHVs`, `parameterID`).

## 1. Arhitektonska pravila za DDM Sensitivity + Reliability (`save`/`restore` i `OpenSeesMP`/`SP`)

Da bi OpenSees model radio pouzdano i bez tihih pogrešaka u **Sensitivity + Reliability** analizama (posebno pri korištenju `Database` `save`/`restore`, paralelnih Monte Carlo / FORM / SORM / DDM evaluacija u `OpenSeesMP` ili domenske dekompozicije u `OpenSeesSP`), svaki upotrijebljeni objekt mora zadovoljiti **četiri razine spremnosti**:

1. **Razina 1: Stvarna serijalizacija (`sendSelf` i `recvSelf`)**
   - Klasa mora slati i primati sve svoje parametre i unutarnje stanje preko `Channel` metoda (`sendVector`, `sendID`, `sendMatrix`, `sendObj`, `sendSelf` na podobjektima). 
   - **Iznimka (`STATELESS_OK`):** Bezparametarske kvadraturne klase u `BeamIntegration` (npr. `LobattoBeamIntegration`, `LegendreBeamIntegration`) nemaju nijednu člansku varijablu; njihov `return 0;` je namjeran i potpuno ispravan jer ih `classTag` u potpunosti određuje.
   - **Najopasniji bug (`STUB_ZERO`):** Klase koje imaju članske varijable, ali im `sendSelf`/`recvSelf` samo vraćaju `0` bez I/O poziva. Takve klase **ne prijavljuju grešku**, nego tiho stvaraju neinicijalizirane objekte s nulama ili smećem u memoriji.
2. **Razina 2: Registracija u `FEM_ObjectBrokerAllClasses.cpp`**
   - Čak i uz savršen `sendSelf`/`recvSelf`, rekonstrukcija objekta u `OpenSeesMP`/`SP` ili pri `restore` poziva `FEM_ObjectBrokerAllClasses::getNew*` prema `classTag`-u. Ako `case` nedostaje u Brokeru, `recvSelf` nikada neće uspjeti.
3. **Razina 3: Parameter i DDM Sensitivity metode**
   - `PARAM_ONLY` (`setParameter` / `updateParameter` / `activateParameter`): dovoljno za uzorkovanje (Monte Carlo, LHS, Importance Sampling) i gradijente konačnim razlikama (*finite differences*), ali NE za analitički DDM.
   - `FULL_DDM` (dodatno `get*Sensitivity` i `commitSensitivity`, odnosno `getLocationsDeriv`/`getWeightsDeriv` za `BeamIntegration` i `getBasicDisplSensitivity`/`ShapeSensitivity` za `CrdTransf`): nužno za analitičku metodu izravnog diferenciranja (DDM) u FORM/SORM i gradijentnom optimiranju.
4. **Razina 4: Serijalizacija DDM povijesnih varijabli (`SHVs`) i `parameterID`**
   - **Kritična razlika za `save`/`restore` i `OpenSeesSP`:** Za neovisne paralelne evaluacije od nule ($t = 0$, npr. svaki procesor u `OpenSeesMP` pokreće vlastitu točku uzorka od početka) dovoljno je da `sendSelf`/`recvSelf` prenose parametre modela i klasično stanje. Međutim, za **checkpointing (`save`/`restore`) usred inkrementalne nelinearne DDM analize** ili migraciju poddomena usred analize, materijali i elementi moraju u `sendSelf`/`recvSelf` serijalizirati i matricu `SHVs` (Sensitivity History Variables) te `parameterID`. U trenutačnom `OpenSees-Master` to radi **samo 6 od 38 materijala s `SHVs`**!

## 2. Objedinjena statistika za svih 7 obitelji (629 konkretnih klasa)

| Kategorija | Ukupno | `sendSelf`/`recvSelf` OK | U `ObjectBroker` | Nema / STUB / Asim. | `FULL_DDM` | `PARAM_ONLY` | `DDM_PARTIAL` | **100% spremno** (SR + Broker + `FULL_DDM`) | **Kritična rupa** (Sens/Param, ali STUB SR) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **UniaxialMaterial (`SRC/material/uniaxial`)** | 197 | 178 | 135 | **19** | 34 | 23 | 1 | **26** | **2** |
| **NDMaterial (`SRC/material/nD`)** | 129 | 108 | 66 | **21** | 18 | 74 | 0 | **9** | **13** |
| **SectionForceDeformation (`SRC/material/section`)** | 46 | 39 | 32 | **7** | 21 | 9 | 0 | **20** | **1** |
| **Element (`SRC/element`)** | 222 | 167 | 121 | **55** | 39 | 59 | 2 | **20** | **13** |
| **CrdTransf (`SRC/coordTransformation`)** | 10 | 9 | 6 | **1** | 3 | 0 | 1 | **2** | **0** |
| **BeamIntegration (`SRC/element/forceBeamColumn`)** | 21 | 21 | 21 | **0** | 8 | 1 | 3 | **8** | **0** |
| **Damping (`SRC/damping`)** | 4 | 4 | 4 | **0** | 0 | 2 | 0 | **0** | **0** |
| **UKUPNO** | **629** | **526** | **385** | **103** | **123** | **168** | **7** | **85** | **29** |

## 3. Detaljni pregled: `CrdTransf`, `BeamIntegration` i `Damping`

### 3.1. `CrdTransf` (10 konkretnih klasa, `SRC/coordTransformation`)

Ključni nalazi:
- Svih **6 standardnih transformacija** (`LinearCrdTransf2d/3d`, `PDeltaCrdTransf2d/3d`, `CorotCrdTransf2d/3d`) ima stvarni `sendSelf`/`recvSelf` i registrirano je u `FEM_ObjectBrokerAllClasses::getNewCrdTransf`.
- **Važna zamka za DDM Sensitivity:** `PDeltaCrdTransf2d`, `PDeltaCrdTransf3d` i `CorotCrdTransf3d` **nemaju implementiranu nijednu DDM Sensitivity metodu** (nasljeđuju praznu bazu iz `CrdTransf.cpp`). Za 2D geometrijski nelinearni DDM potrebno je koristiti `CorotCrdTransf2d`, a za 3D trenutačno samo `LinearCrdTransf3d` implementira `getBasicDisplSensitivity` (bez `ShapeSensitivity`).
- **Nedostaju u Brokeru:** `Corot3DBattini`, `CorotCrdTransfWarping2d`, `CorotCrdTransfWarping3d` (imaju stvarni `sendSelf`/`recvSelf`, ali nisu u `FEM_ObjectBrokerAllClasses.cpp`), dok `BasicFrameTransf3d` nema ni `sendSelf`/`recvSelf` ni Broker.

| Klasa | `sendSelf` | `recvSelf` | Broker | Sensitivity razina | Implementirane Sensitivity metode | Zaglavlje (`.h`) |
| :--- | :---: | :---: | :---: | :---: | :--- | :--- |
| `BasicFrameTransf3d` | `MISSING` | `MISSING` | **Ne** | `NONE` | `-` | `coordTransformation/Frame/BasicFrameTransf.h` |
| `Corot3DBattini` | `REAL` | `REAL` | **Ne** | `NONE` | `-` | `coordTransformation/Corot3DBattini.h` |
| `CorotCrdTransf2d` | `REAL` | `REAL` | Da | `FULL_DDM` | `getBasicDisplSensitivity, getBasicTrialDispShapeSensitivity, getGlobalResistingForceShapeSensitivity, isShapeSensitivity` | `coordTransformation/CorotCrdTransf2d.h` |
| `CorotCrdTransf3d` | `REAL` | `REAL` | Da | `NONE` | `-` | `coordTransformation/CorotCrdTransf3d.h` |
| `CorotCrdTransfWarping2d` | `REAL` | `REAL` | **Ne** | `FULL_DDM` | `getBasicDisplSensitivity, getBasicTrialDispShapeSensitivity, getGlobalResistingForceShapeSensitivity, isShapeSensitivity` | `coordTransformation/CorotCrdTransfWarping2d.h` |
| `CorotCrdTransfWarping3d` | `REAL` | `REAL` | **Ne** | `NONE` | `-` | `coordTransformation/CorotCrdTransfWarping3d.h` |
| `LinearCrdTransf2d` | `REAL` | `REAL` | Da | `FULL_DDM` | `getBasicDisplSensitivity, getBasicTrialDispShapeSensitivity, getGlobalResistingForceShapeSensitivity, isShapeSensitivity` | `coordTransformation/LinearCrdTransf2d.h` |
| `LinearCrdTransf3d` | `REAL` | `REAL` | Da | `DDM_PARTIAL` | `getBasicDisplSensitivity` | `coordTransformation/LinearCrdTransf3d.h` |
| `PDeltaCrdTransf2d` | `REAL` | `REAL` | Da | `NONE` | `-` | `coordTransformation/PDeltaCrdTransf2d.h` |
| `PDeltaCrdTransf3d` | `REAL` | `REAL` | Da | `NONE` | `-` | `coordTransformation/PDeltaCrdTransf3d.h` |

#### 3.1.1. Detaljna analiza 3D (6-DOF) geometrijskih transformacija, `-jntOffset` i budućih nadogradnji

U 3D (6-DOF) modelima (`model basic -ndm 3 -ndf 6`) dostupne su četiri glavne geometrijske transformacije (`TclGeomTransfCommand.cpp` L228-238 i `SRC/interpreter/OpenSeesCrdTransfCommands.cpp`):

| Transformacija (naredba) | C++ klasa | 3D (6-DOF) `-jntOffset` | Velike rotacije | Tangentna krutost | `sendSelf` / `recvSelf` | `ObjectBroker` (`save`/`restore`, `MP`) | DDM Sensitivity |
| :--- | :--- | :---: | :---: | :--- | :---: | :---: | :---: |
| `Linear` | `LinearCrdTransf3d` | **Da** (male rotacije) | Ne | Simetrična | `REAL` | **Da** | `DDM_PARTIAL` (`getBasicDisplSensitivity`, bez `ShapeSensitivity`) |
| `PDelta` | `PDeltaCrdTransf3d` | **Da** (male rotacije) | Samo P-Delta | Simetrična (opcija `-consistent`) | `REAL` | **Da** | **Ne** (`NONE`) |
| `Corotational` | `CorotCrdTransf3d` | **NE** (poništava na 0!) | Da | Konzistentna (kvaternioni) | `REAL` | **Da** | **Ne** (`NONE`) |
| `CorotationalBattini` | `Corot3DBattini` | **DA (egzaktno za velike rotacije!)** | Da (do $\pi$, simetričan okvir) | Nesimetrična (opcija `-symmetric`) | `REAL` (šalje i `voI, voJ, symmetric`) | **NE** (nedostaje `case`!) | **Ne** (`NONE`) |

**Ključne tehničke spoznaje iz izvornog koda (za budući razvoj):**

1. **Klasični `CorotCrdTransf3d` (`geomTransf Corotational`) NE podržava `-jntOffset`:**
   - Iako Tcl i OpenSeesPy parser prihvaćaju `-jntOffset dXi dYi dZi dXj dYj dZj`, konstruktor u `SRC/coordTransformation/CorotCrdTransf3d.cpp` (L132-137) ispisuje `CorotCrdTransf3d::CorotCrdTransf3d: rigid joint zones not implemented yet` i **briše oba vektora na nulu** (`nodeIOffset.Zero(); nodeJOffset.Zero();`).
   - Dodatno, `getBasicTrialVel()` i `getBasicTrialAccel()` imaju upozorenja, a `getPointGlobalCoordFromLocal`, `getPointGlobalDisplFromBasic` i `getPointLocalDisplFromBasic` nisu implementirani.

2. **Novi `Corot3DBattini` (`geomTransf CorotationalBattini`) je preporučena osnova za 3D korotaciju s `-jntOffset`:**
   - Temelji se na Battini & Pacoste (2002) i Perez & Filippou (2024): simetričan lokalni okvir neovisan o redoslijedu čvorova I-J, pravi logaritam lokalnih rotacija (do $\pi$), egzaktna konzistentna tangenta.
   - Krute zone `-jntOffset` (`Corot3DBattini.h` L49-59, `Corot3DBattini.cpp` L325-333, L456-457, L1090-1091) rotiraju zajedno sa svojim čvorovima ($v = R_g v_0$) uz egzaktnu transformaciju pomaka, brzina, sila i tangentne krutosti ($K_{\text{node}} = A^T K_{\text{end}} A + K_{\text{off}}$). Verificirano u ugrađenom testu `SRC/coordTransformation/tests/Offsets3D.tcl` do rotacija $> 2\text{ rad}$.
   - **Zahtjev za solver:** Konzistentna tangenta je općenito nesimetrična (koristiti `UmfPack`, `BandGeneral` ili `SparseGeneral`). Opcionalna zastavica `-symmetric` uzima simetrični dio $(K + K^T)/2$, ali kod izvijanja matrica i dalje ne mora biti pozitivno definitna (SPD solveri mogu zakazati).
   - **Trenutačna ograničenja `Corot3DBattini`:** Opterećenja po elementu `p0` primjenjuju se u početnom lokalnom okviru; `getBasicTrialAccel()` zanemaruje član $(dB/dt)\,v$; `getPointGlobalDisplFromBasic` i `getPointLocalDisplFromBasic` nisu implementirani.

3. **Što konkretno nedostaje za kasniju nadogradnju 3D transformacija (`DDM` + `save`/`restore` + `OpenSeesMP`):**
   - **Za `save`/`restore` i `OpenSeesMP` (vrlo lagana P0 zakrpa):** `Corot3DBattini` već ima potpuno ispravan `sendSelf()` i `recvSelf()` (`Corot3DBattini.cpp` L1223-1300, ukupno 46 double vrijednosti uključujući kvaternione, `ub`, `symmetricTangent` i `voI/voJ`). Jedino što nedostaje za rad u `Database` i `OpenSeesMP`/`SP` jest dodati `case CRDTR_TAG_Corot3DBattini: return new Corot3DBattini();` u `FEM_ObjectBrokerAllClasses::getNewCrdTransf` (`SRC/actor/objectBroker/FEM_ObjectBrokerAllClasses.cpp`), te isto za `CorotCrdTransfWarping2d` i `CorotCrdTransfWarping3d`.
   - **Za analitički DDM u 3D (P3 razvoj):**
     - `Corot3DBattini` (prioritetni kandidat jer već ima egzaktnu konzistentnu matricu $B$ i egzaktne 3D krute offsete!): implementirati `getBasicDisplSensitivity(int gradNumber)` (kao $B \cdot \partial u_g / \partial \theta$ uz transformaciju offseta $A$), te za oblikovnu osjetljivost (`ShapeSensitivity`) implementirati `isShapeSensitivity()`, `getBasicTrialDispShapeSensitivity()` i `getGlobalResistingForceShapeSensitivity(...)` po uzoru na `CorotCrdTransf2d.cpp`.
     - `PDeltaCrdTransf2d` i `PDeltaCrdTransf3d`: implementirati `getBasicDisplSensitivity` i `ShapeSensitivity` (posebno korisno za 3D okvire bez velikih rotacija gdje su `PDelta` + `-jntOffset` standard).
     - `LinearCrdTransf3d`: nadopuniti `ShapeSensitivity` metode (već ima `getBasicDisplSensitivity`).
     - `CorotCrdTransf3d`: ako se želi zadržati kao alternativa, nedostaju i `-jntOffset` i sve DDM Sensitivity metode (zbog modernije arhitekture i egzaktne tangente racionalnije je ulagati razvoj DDM-a u `Corot3DBattini`).

### 3.2. `BeamIntegration` (21 konkretna klasa, `SRC/element/forceBeamColumn`)

Ključni nalazi:
- **21/21 (100%) ispravno za `sendSelf`/`recvSelf` i `ObjectBroker`!**
- **8 standardnih kvadraturnih pravila** (`Lobatto`, `Legendre`, `Radau`, `NewtonCotes`, `Simpson`, `CompositeSimpson`, `Trapezoidal`, `Chebyshev`) su bezparametarski (*stateless*) objekti bez članskih varijabli, pa je njihov `return 0;` namjeran i potpuno siguran (`STATELESS_OK`), a svi su registrirani u `FEM_ObjectBrokerAllClasses::getNewBeamIntegration`.
- **13 parametarskih klasa** (plastični zglobovi i korisničke točke/težine) imaju stvarni `REAL` `sendSelf`/`recvSelf` i sve su u Brokeru. Njih **8** podržava puni DDM za osjetljivost na duljine plastičnih zglobova $L_p$ (`setParameter`/`updateParameter` + `getLocationsDeriv`/`getWeightsDeriv`).

| Klasa | `sendSelf` | `recvSelf` | Broker | Sensitivity | Metode |
| :--- | :---: | :---: | :---: | :---: | :--- |
| `ChebyshevBeamIntegration` | `STATELESS_OK` | `STATELESS_OK` | Da | `NONE` | `-` |
| `CompositeSimpsonBeamIntegration` | `STATELESS_OK` | `STATELESS_OK` | Da | `NONE` | `-` |
| `ConcentratedCurvatureBeamIntegration` | `REAL` | `REAL` | Da | `FULL_DDM` | `setParameter, updateParameter, activateParameter, getSensitivity` |
| `ConcentratedPlasticityBeamIntegration` | `REAL` | `REAL` | Da | `DDM_PARTIAL` | `getSensitivity` |
| `DistHingeIntegration` | `REAL` | `REAL` | Da | `FULL_DDM` | `setParameter, updateParameter, activateParameter, getSensitivity` |
| `FixedLocationBeamIntegration` | `REAL` | `REAL` | Da | `DDM_PARTIAL` | `activateParameter, getSensitivity` |
| `HingeEndpointBeamIntegration` | `REAL` | `REAL` | Da | `FULL_DDM` | `setParameter, updateParameter, activateParameter, getSensitivity` |
| `HingeMidpointBeamIntegration` | `REAL` | `REAL` | Da | `FULL_DDM` | `setParameter, updateParameter, activateParameter, getSensitivity` |
| `HingeRadauBeamIntegration` | `REAL` | `REAL` | Da | `FULL_DDM` | `setParameter, updateParameter, activateParameter, getSensitivity` |
| `HingeRadauTwoBeamIntegration` | `REAL` | `REAL` | Da | `FULL_DDM` | `setParameter, updateParameter, activateParameter, getSensitivity` |
| `LegendreBeamIntegration` | `STATELESS_OK` | `STATELESS_OK` | Da | `NONE` | `-` |
| `LobattoBeamIntegration` | `STATELESS_OK` | `STATELESS_OK` | Da | `NONE` | `-` |
| `LowOrderBeamIntegration` | `REAL` | `REAL` | Da | `FULL_DDM` | `setParameter, updateParameter, activateParameter, getSensitivity` |
| `MidDistanceBeamIntegration` | `REAL` | `REAL` | Da | `DDM_PARTIAL` | `activateParameter, getSensitivity` |
| `NewtonCotesBeamIntegration` | `STATELESS_OK` | `STATELESS_OK` | Da | `NONE` | `-` |
| `RadauBeamIntegration` | `STATELESS_OK` | `STATELESS_OK` | Da | `NONE` | `-` |
| `RegularizedHingeIntegration` | `REAL` | `REAL` | Da | `FULL_DDM` | `setParameter, updateParameter, activateParameter, getSensitivity` |
| `SimpsonBeamIntegration` | `STATELESS_OK` | `STATELESS_OK` | Da | `NONE` | `-` |
| `TrapezoidalBeamIntegration` | `STATELESS_OK` | `STATELESS_OK` | Da | `NONE` | `-` |
| `UserDefinedBeamIntegration` | `REAL` | `REAL` | Da | `PARAM_ONLY` | `setParameter, updateParameter` |
| `UserDefinedHingeIntegration` | `REAL` | `REAL` | Da | `NONE` | `-` |

### 3.3. `Damping` (4 konkretne klase, `SRC/damping`)

Ključni nalazi:
- Sve 4 klase imaju stvarni `sendSelf`/`recvSelf` i registrirane su u `FEM_ObjectBrokerAllClasses::getNewDamping`.
- `UniformDamping` i `SecStifDamping` podržavaju `setParameter`/`updateParameter` (`PARAM_ONLY`, korisno za uzorkovanje/Monte Carlo i konačne razlike), ali **nijedna `Damping` klasa još nema analitički DDM** (`getDampingForceSensitivity`).

| Klasa | `sendSelf` | `recvSelf` | Broker | Sensitivity | Zaglavlje (`.h`) |
| :--- | :---: | :---: | :---: | :---: | :--- |
| `SecStifDamping` | `REAL` | `REAL` | Da | `PARAM_ONLY` | `damping/SecStifDamping.h` |
| `URDDamping` | `REAL` | `REAL` | Da | `NONE` | `damping/URDDamping.h` |
| `URDDampingbeta` | `REAL` | `REAL` | Da | `NONE` | `damping/URDDampingbeta.h` |
| `UniformDamping` | `REAL` | `REAL` | Da | `PARAM_ONLY` | `damping/UniformDamping.h` |

## 4. Dubinska analiza: serijalizacija `SHVs` i `parameterID` u `sendSelf`/`recvSelf`

Za inkrementalne nelinearne DDM analize klase pohranjuju povijesne gradijente u matricu **`SHVs`** (*Sensitivity History Variables*) i aktivni parametar u **`parameterID`**. Ako se pozove `Database::saveState` / `restoreState` ili podjela domene u `OpenSeesSP` **usred** nelinearne DDM analize, samo klase koje eksplicitno šalju i primaju `SHVs` i `parameterID` očuvat će točnost DDM gradijenata.

Od ukupno **38 klasa koje u zaglavlju deklariraju `SHVs`**:
- **Samo 6 klasa serijalizira `SHVs` i `parameterID`** u `sendSelf`/`recvSelf` (uzorci za buduće nadogradnje!).
- **Čak 32 klasa NE serijalizira `SHVs`**, pa se povijest osjetljivosti gubi nakon `restore`-a ili migracije objekta!

### 4.1. Klase koje ISPRAVNO serijaliziraju `SHVs` i `parameterID` (referentni uzorci)

| Klasa | Tip | `sendSelf`/`recvSelf` šalje `SHVs` | Šalje `parameterID` | U `ObjectBroker` | Datoteka |
| :--- | :--- | :---: | :---: | :---: | :--- |
| `BoucWenMaterial` | `UniaxialMaterial` | Da | Da | Da | `material/uniaxial/BoucWenMaterial.h` |
| `Concrete02` | `UniaxialMaterial` | Da | Da | Da | `material/uniaxial/Concrete02.h` |
| `Concrete02IS` | `UniaxialMaterial` | Da | Da | Da | `material/uniaxial/Concrete02IS.h` |
| `HardeningMaterial` | `UniaxialMaterial` | Da | Da | Da | `material/uniaxial/HardeningMaterial.h` |
| `Steel01` | `UniaxialMaterial` | Da | Da | Da | `material/uniaxial/Steel01.h` |
| `Steel02` | `UniaxialMaterial` | Da | Da | Da | `material/uniaxial/Steel02.h` |
| `BbarBrickWithSensitivity` | `Element` | Da (sensitivity state) | Da | **Ne** | `element/brick/BbarBrickWithSensitivity.cpp` |
| `DispBeamColumn2dWithSensitivity` | `Element` | Da (sensitivity state) | Da | **Ne** | `element/dispBeamColumn/DispBeamColumn2dWithSensitivity.cpp` |
| `DispBeamColumn3dWithSensitivity` | `Element` | Da (sensitivity state) | Da | **Ne** | `element/dispBeamColumn/DispBeamColumn3dWithSensitivity.cpp` |
| `FourNodeQuadWithSensitivity` | `Element` | Da (sensitivity state) | Da | **Ne** | `element/fourNodeQuad/FourNodeQuadWithSensitivity.cpp` |

*Napomena:* 4 `*WithSensitivity` elementa (`BbarBrickWithSensitivity`, `DispBeamColumn2dWithSensitivity`, `DispBeamColumn3dWithSensitivity`, `FourNodeQuadWithSensitivity`) imaju implementiranu serijalizaciju stanja osjetljivosti, ali **nisu registrirani u `FEM_ObjectBrokerAllClasses.cpp`**.

### 4.2. Klase koje IMAJU `SHVs`, ali ih NE serijaliziraju u `sendSelf`/`recvSelf` (32 klase)

| Klasa | Grupa | U `ObjectBroker` | Rizik kod `save`/`restore` usred DDM-a | Datoteka |
| :--- | :--- | :---: | :--- | :--- |
| `AcousticMedium` | `material` | Ne | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/nD/AcousticMedium.h` |
| `CapPlasticity` | `material` | Ne | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/nD/CapPlasticity.h` |
| `ConcreteMcftNonLinear7` | `material` | Ne | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/nD/ConcreteMcftNonLinear7.h` |
| `J2BeamFiber2d` | `material` | Da | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/nD/J2BeamFiber2d.h` |
| `J2BeamFiber3d` | `material` | Da | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/nD/J2BeamFiber3d.h` |
| `J2PlateFibre` | `material` | Da | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/nD/J2PlateFibre.h` |
| `LinearCap` | `material` | Ne | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/nD/LinearCap.h` |
| `MultiYieldSurfaceClay` | `material` | Ne | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/nD/soil/MultiYieldSurfaceClay.h` |
| `Elliptical2` | `material` | Da | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/section/Elliptical2.h` |
| `FiberSection3dThermal` | `material` | Da | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/section/FiberSection3dThermal.h` |
| `FiberSectionWarping3d` | `material` | Da | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/section/FiberSectionWarping3d.h` |
| `Concrete01` | `material` | Da | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/uniaxial/Concrete01.h` |
| `Concrete05` | `material` | Ne | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/uniaxial/Concrete05.h` |
| `Concrete06` | `material` | Da | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/uniaxial/Concrete06.h` |
| `ConcreteCM` | `material` | Da | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/uniaxial/ConcreteCM.h` |
| `ConfinedConcrete01` | `material` | Da | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/uniaxial/ConfinedConcrete01.h` |
| `EPPGapMaterial` | `material` | Da | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/uniaxial/EPPGapMaterial.h` |
| `FRPConfinedConcrete` | `material` | Da | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/uniaxial/FRPConfinedConcrete.h` |
| `FRPConfinedConcrete02` | `material` | Ne | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/uniaxial/FRPConfinedConcrete02.h` |
| `HardeningMaterial2` | `material` | Ne | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/uniaxial/HardeningMaterial2.h` |
| `HystereticAsym` | `material` | Da | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/uniaxial/HystereticAsym.h` |
| `HystereticPoly` | `material` | Da | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/uniaxial/HystereticPoly.h` |
| `HystereticSmooth` | `material` | Da | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/uniaxial/HystereticSmooth.h` |
| `SecantConcrete` | `material` | Ne | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/uniaxial/SecantConcrete.h` |
| `SmoothPSConcrete` | `material` | Ne | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/uniaxial/SmoothPSConcrete.h` |
| `Bilinear` | `material` | Ne | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/uniaxial/snap/Bilinear.h` |
| `StainlessECThermal` | `material` | Da | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/uniaxial/StainlessECThermal.h` |
| `Steel01Thermal` | `material` | Da | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/uniaxial/Steel01Thermal.h` |
| `SteelBRB` | `material` | Ne | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/uniaxial/SteelBRB.h` |
| `SteelECThermal` | `material` | Da | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/uniaxial/SteelECThermal.h` |
| `SteelMP` | `material` | Ne | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/uniaxial/SteelMP.h` |
| `UniaxialJ2Plasticity` | `material` | Ne | Gubi `SHVs` i `parameterID` nakon `recvSelf` | `material/uniaxial/UniaxialJ2Plasticity.h` |

### 4.3. Referentni C++ obrazac za naknadno dodavanje `SHVs` u `sendSelf`/`recvSelf`

Uzorak koji već ispravno koriste `Steel02.cpp`, `Steel01.cpp`, `Concrete02.cpp` i `BoucWenMaterial.cpp`:

```cpp
// U sendSelf(int commitTag, Channel &theChannel):
// 1) Uključi parameterID i dimenzije SHVs (0, 0 ako je SHVs == nullptr) u ID/Vector:
static ID shvInfo(3);
shvInfo(0) = parameterID;
shvInfo(1) = (SHVs != nullptr) ? SHVs->noRows() : 0;
shvInfo(2) = (SHVs != nullptr) ? SHVs->noCols() : 0;
if (theChannel.sendID(dbTag, commitTag, shvInfo) < 0) return -1;
if (SHVs != nullptr && theChannel.sendMatrix(dbTag, commitTag, *SHVs) < 0) return -1;

// U recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker):
static ID shvInfo(3);
if (theChannel.recvID(dbTag, commitTag, shvInfo) < 0) return -1;
parameterID = shvInfo(0);
if (SHVs != nullptr) { delete SHVs; SHVs = nullptr; }
if (shvInfo(1) > 0 && shvInfo(2) > 0) {
    SHVs = new Matrix(shvInfo(1), shvInfo(2));
    if (theChannel.recvMatrix(dbTag, commitTag, *SHVs) < 0) return -1;
}
```

## 5. Prioritizirani plan (Roadmap) za buduća ažuriranja u `OpenSees-Master`

### Prioritet P0 (brze pobjede, mali rizik): Registracija u `FEM_ObjectBrokerAllClasses.cpp`
Dodati nedostajuće `case CLASS_TAG_*: return new ClassName();` grane za klase koje **već imaju** i `sendSelf`/`recvSelf` i `FULL_DDM` Sensitivity:
- **UniaxialMaterial (7):** `SteelMP`, `UniaxialJ2Plasticity`, `SecantConcrete`, `SmoothPSConcrete`, `HardeningMaterial2`, `ElasticBDMaterial`, `CoulombDamperMaterial`.
- **NDMaterial (6):** `BeamFiberMaterial`, `BeamFiberMaterial2d`, `BeamFiberMaterial2dPS`, `MultiYieldSurfaceClay`, `AcousticMedium`, `IncrementalElasticIsotropicThreeDimensional`.
- **Element (13):** `FourNodeQuadWithSensitivity`, `DispBeamColumn2dWithSensitivity`, `DispBeamColumn3dWithSensitivity`, `BbarBrickWithSensitivity`, `ForceBeamColumnCBDI2d`, `ForceBeamColumnCBDI3d`, `ForceBeamColumnWarping2d`, `ForceBeamColumn2dThermal`, `ForceBeamColumn3dThermal`, `AxEqDispBeamColumn2d`, `DispBeamColumn3dID`, `DispBeamColumnWarping3d`, `ZeroLengthVG_HG`.
- **CrdTransf (3):** `CorotCrdTransfWarping2d`, `CorotCrdTransfWarping3d`, `Corot3DBattini`.

### Prioritet P1 (ključno za `save`/`restore` usred DDM analize): Dodavanje `SHVs` i `parameterID` serijalizacije
Prvo pokriti najkorištenije materijale u okvirima i zidovima koji već imaju `FULL_DDM` i nalaze se u Brokeru, ali gube `SHVs`:
- `Concrete01`, `ConfinedConcrete01`, `FRPConfinedConcrete`, `HystereticAsym`, `HystereticPoly`, `HystereticSmooth`, `EPPGapMaterial`, `J2BeamFiber2d`, `J2BeamFiber3d`, `J2PlateFibre`, `Elliptical2`.

### Prioritet P2 (zamjena opasnih `STUB_ZERO`/`STUB_NEG` implementacija s Sensitivity podrškom)
- **UniaxialMaterial:** `SteelBRB` (`STUB_NEG`, `FULL_DDM`), `Bilinear` (`uniaxial/snap`, `STUB_ZERO`, `PARAM_ONLY`), te asimetrični `ResilienceMaterialHR` (`recvSelf` je `STUB_NEG`).
- **SectionForceDeformation:** `WFFiberSection2d` (`STUB_NEG`, `FULL_DDM`).
- **NDMaterial:** `ConcreteMcftNonLinear5`, `ConcreteMcftNonLinear7`, `LinearCap` (`STUB_ZERO`, `FULL_DDM`), te geotehnički modeli `ManzariDafalias*RO`, `J2CyclicBoundingSurface*`, `StressDensityModel`, `ASDPlasticMaterial3D`, `CapPlasticity`, `VonPapaDamage`.
- **Element:** `ElasticForceBeamColumn2d/3d/Warping2d`, `BeamColumnwLHNMYS`, `IGAKLShell`, `PFEMElement2DBubble/2DCompressible/3DBubble`, `XMUelements` (`*WithSensitivity`).

### Prioritet P3 (proširenje DDM Sensitivityja na geometrijsku nelinearnost i prigušenje)
- Implementirati `getBasicDisplSensitivity` i `ShapeSensitivity` u `Corot3DBattini` (preferirana 3D korotacijska transformacija s egzaktnim `-jntOffset`), `PDeltaCrdTransf2d`, `PDeltaCrdTransf3d` i `CorotCrdTransf3d`, te nadopuniti `ShapeSensitivity` u `LinearCrdTransf3d`.
- Implementirati analitički DDM (`getDampingForceSensitivity` / `commitSensitivity`) u `UniformDamping` i `SecStifDamping`.

## 6. Zlatna lista: 100% spremni za DDM Sensitivity + `save`/`restore` + `OpenSeesMP`

Kriterij: stvarni `sendSelf`/`recvSelf` (ili `STATELESS_OK`) + registrirano u `FEM_ObjectBrokerAllClasses.cpp` + `FULL_DDM` Sensitivity.

### 6.1. UniaxialMaterial (26 klasa)

| Klasa | `sendSelf`/`recvSelf` | Serijalizira `SHVs`? | Zaglavlje (`.h`) |
| :--- | :---: | :---: | :--- |
| `BoucWenMaterial` | `REAL` | **Da** | `material/uniaxial/BoucWenMaterial.h` |
| `Concrete01` | `REAL` | **Ne (gubi SHVs!)** | `material/uniaxial/Concrete01.h` |
| `Concrete02` | `REAL` | **Da** | `material/uniaxial/Concrete02.h` |
| `Concrete02IS` | `REAL` | **Da** | `material/uniaxial/Concrete02IS.h` |
| `ConfinedConcrete01` | `REAL` | **Ne (gubi SHVs!)** | `material/uniaxial/ConfinedConcrete01.h` |
| `ContinuumUniaxial` | `REAL` | N/A (bez SHVs) | `material/uniaxial/ContinuumUniaxial.h` |
| `ENTMaterial` | `REAL` | N/A (bez SHVs) | `material/uniaxial/ENTMaterial.h` |
| `EPPGapMaterial` | `REAL` | **Ne (gubi SHVs!)** | `material/uniaxial/EPPGapMaterial.h` |
| `ElasticMaterial` | `REAL` | N/A (bez SHVs) | `material/uniaxial/ElasticMaterial.h` |
| `ElasticMaterialThermal` | `REAL` | N/A (bez SHVs) | `material/uniaxial/ElasticMaterialThermal.h` |
| `FRPConfinedConcrete` | `REAL` | **Ne (gubi SHVs!)** | `material/uniaxial/FRPConfinedConcrete.h` |
| `HardeningMaterial` | `REAL` | **Da** | `material/uniaxial/HardeningMaterial.h` |
| `HystereticAsym` | `REAL` | **Ne (gubi SHVs!)** | `material/uniaxial/HystereticAsym.h` |
| `HystereticPoly` | `REAL` | **Ne (gubi SHVs!)** | `material/uniaxial/HystereticPoly.h` |
| `HystereticSmooth` | `REAL` | **Ne (gubi SHVs!)** | `material/uniaxial/HystereticSmooth.h` |
| `InitStrainMaterial` | `REAL` | N/A (bez SHVs) | `material/uniaxial/InitStrainMaterial.h` |
| `MinMaxMaterial` | `REAL` | N/A (bez SHVs) | `material/uniaxial/MinMaxMaterial.h` |
| `MultiplierMaterial` | `REAL` | N/A (bez SHVs) | `material/uniaxial/MultiplierMaterial.h` |
| `ParallelMaterial` | `REAL` | N/A (bez SHVs) | `material/uniaxial/ParallelMaterial.h` |
| `PathIndependentMaterial` | `REAL` | N/A (bez SHVs) | `material/uniaxial/PathIndependentMaterial.h` |
| `PenaltyMaterial` | `REAL` | N/A (bez SHVs) | `material/uniaxial/PenaltyMaterial.h` |
| `Steel01` | `REAL` | **Da** | `material/uniaxial/Steel01.h` |
| `Steel01Thermal` | `REAL` | **Ne (gubi SHVs!)** | `material/uniaxial/Steel01Thermal.h` |
| `Steel02` | `REAL` | **Da** | `material/uniaxial/Steel02.h` |
| `SteelECThermal` | `REAL` | **Ne (gubi SHVs!)** | `material/uniaxial/SteelECThermal.h` |
| `TensionOnlyMaterial` | `REAL` | N/A (bez SHVs) | `material/uniaxial/TensionOnlyMaterial.h` |

### 6.2. NDMaterial (9 klasa)

| Klasa | `sendSelf`/`recvSelf` | Serijalizira `SHVs`? | Zaglavlje (`.h`) |
| :--- | :---: | :---: | :--- |
| `ElasticIsotropicBeamFiber` | `INHERITED_REAL (from ElasticIsotropicMaterial)` | N/A (bez SHVs) | `material/nD/ElasticIsotropicBeamFiber.h` |
| `ElasticIsotropicBeamFiber2d` | `INHERITED_REAL (from ElasticIsotropicMaterial)` | N/A (bez SHVs) | `material/nD/ElasticIsotropicBeamFiber2d.h` |
| `ElasticIsotropicThreeDimensional` | `REAL` | N/A (bez SHVs) | `material/nD/ElasticIsotropicThreeDimensional.h` |
| `ElasticOrthotropicThreeDimensional` | `REAL` | N/A (bez SHVs) | `material/nD/ElasticOrthotropicThreeDimensional.h` |
| `J2BeamFiber2d` | `REAL` | **Ne (gubi SHVs!)** | `material/nD/J2BeamFiber2d.h` |
| `J2BeamFiber3d` | `REAL` | **Ne (gubi SHVs!)** | `material/nD/J2BeamFiber3d.h` |
| `J2PlateFibre` | `REAL` | **Ne (gubi SHVs!)** | `material/nD/J2PlateFibre.h` |
| `PlaneStressMaterial` | `REAL` | N/A (bez SHVs) | `material/nD/PlaneStressMaterial.h` |
| `PlateFiberMaterial` | `REAL` | N/A (bez SHVs) | `material/nD/PlateFiberMaterial.h` |

### 6.3. SectionForceDeformation (20 klasa)

| Klasa | `sendSelf`/`recvSelf` | Serijalizira `SHVs`? | Zaglavlje (`.h`) |
| :--- | :---: | :---: | :--- |
| `ElasticBDShearSection2d` | `REAL` | N/A (bez SHVs) | `material/section/ElasticBDShearSection2d.h` |
| `ElasticSection2d` | `REAL` | N/A (bez SHVs) | `material/section/ElasticSection2d.h` |
| `ElasticSection3d` | `REAL` | N/A (bez SHVs) | `material/section/ElasticSection3d.h` |
| `ElasticShearSection2d` | `REAL` | N/A (bez SHVs) | `material/section/ElasticShearSection2d.h` |
| `ElasticShearSection3d` | `REAL` | N/A (bez SHVs) | `material/section/ElasticShearSection3d.h` |
| `ElasticTubeSection3d` | `REAL` | N/A (bez SHVs) | `material/section/ElasticTubeSection3d.h` |
| `ElasticWarpingShearSection2d` | `REAL` | N/A (bez SHVs) | `material/section/ElasticWarpingShearSection2d.h` |
| `Elliptical2` | `REAL` | **Ne (gubi SHVs!)** | `material/section/Elliptical2.h` |
| `FiberSection2d` | `REAL` | N/A (bez SHVs) | `material/section/FiberSection2d.h` |
| `FiberSection2dThermal` | `REAL` | N/A (bez SHVs) | `material/section/FiberSection2dThermal.h` |
| `FiberSection3d` | `REAL` | N/A (bez SHVs) | `material/section/FiberSection3d.h` |
| `FiberSection3dThermal` | `REAL` | **Ne (gubi SHVs!)** | `material/section/FiberSection3dThermal.h` |
| `FiberSectionAsym3d` | `REAL` | N/A (bez SHVs) | `material/section/FiberSectionAsym3d.h` |
| `FiberSectionWarping3d` | `REAL` | **Ne (gubi SHVs!)** | `material/section/FiberSectionWarping3d.h` |
| `GenericSection1d` | `REAL` | N/A (bez SHVs) | `material/section/GenericSection1d.h` |
| `NDFiberSection2d` | `REAL` | N/A (bez SHVs) | `material/section/NDFiberSection2d.h` |
| `NDFiberSection3d` | `REAL` | N/A (bez SHVs) | `material/section/NDFiberSection3d.h` |
| `NDFiberSectionWarping2d` | `REAL` | N/A (bez SHVs) | `material/section/NDFiberSectionWarping2d.h` |
| `ParallelSection` | `REAL` | N/A (bez SHVs) | `material/section/ParallelSection.h` |
| `SectionAggregator` | `REAL` | N/A (bez SHVs) | `material/section/SectionAggregator.h` |

### 6.4. Element (20 klasa)

| Klasa | `sendSelf`/`recvSelf` | Serijalizira `SHVs`? | Zaglavlje (`.h`) |
| :--- | :---: | :---: | :--- |
| `CoupledZeroLength` | `REAL` | N/A (bez SHVs) | `element/zeroLength/CoupledZeroLength.h` |
| `DispBeamColumn2d` | `REAL` | N/A (bez SHVs) | `element/dispBeamColumn/DispBeamColumn2d.h` |
| `DispBeamColumn2dThermal` | `REAL` | N/A (bez SHVs) | `element/dispBeamColumn/DispBeamColumn2dThermal.h` |
| `DispBeamColumn3d` | `REAL` | N/A (bez SHVs) | `element/dispBeamColumn/DispBeamColumn3d.h` |
| `DispBeamColumn3dThermal` | `REAL` | N/A (bez SHVs) | `element/dispBeamColumn/DispBeamColumn3dThermal.h` |
| `DispBeamColumnAsym3d` | `REAL` | N/A (bez SHVs) | `element/dispBeamColumn/DispBeamColumnAsym3d.h` |
| `DispBeamColumnNL2d` | `REAL` | N/A (bez SHVs) | `element/dispBeamColumn/DispBeamColumnNL2d.h` |
| `DispBeamColumnNL3d` | `REAL` | N/A (bez SHVs) | `element/dispBeamColumn/DispBeamColumnNL3d.h` |
| `ElasticBeam2d` | `REAL` | N/A (bez SHVs) | `element/elasticBeamColumn/ElasticBeam2d.h` |
| `ElasticBeam3d` | `REAL` | N/A (bez SHVs) | `element/elasticBeamColumn/ElasticBeam3d.h` |
| `ForceBeamColumn2d` | `REAL` | N/A (bez SHVs) | `element/forceBeamColumn/ForceBeamColumn2d.h` |
| `ForceBeamColumn3d` | `REAL` | N/A (bez SHVs) | `element/forceBeamColumn/ForceBeamColumn3d.h` |
| `Joint2D` | `REAL` | N/A (bez SHVs) | `element/joint/Joint2D.h` |
| `TimoshenkoBeamColumn2d` | `REAL` | N/A (bez SHVs) | `element/dispBeamColumn/TimoshenkoBeamColumn2d.h` |
| `TimoshenkoBeamColumn3d` | `REAL` | N/A (bez SHVs) | `element/dispBeamColumn/TimoshenkoBeamColumn3d.h` |
| `Truss` | `REAL` | N/A (bez SHVs) | `element/truss/Truss.h` |
| `Truss2` | `REAL` | N/A (bez SHVs) | `element/truss/Truss2.h` |
| `TrussSection` | `REAL` | N/A (bez SHVs) | `element/truss/TrussSection.h` |
| `ZeroLength` | `REAL` | N/A (bez SHVs) | `element/zeroLength/ZeroLength.h` |
| `ZeroLengthSection` | `REAL` | N/A (bez SHVs) | `element/zeroLength/ZeroLengthSection.h` |

### 6.5. CrdTransf (2 klasa)

| Klasa | `sendSelf`/`recvSelf` | Serijalizira `SHVs`? | Zaglavlje (`.h`) |
| :--- | :---: | :---: | :--- |
| `CorotCrdTransf2d` | `REAL` | N/A (bez SHVs) | `coordTransformation/CorotCrdTransf2d.h` |
| `LinearCrdTransf2d` | `REAL` | N/A (bez SHVs) | `coordTransformation/LinearCrdTransf2d.h` |

### 6.6. BeamIntegration (8 klasa)

| Klasa | `sendSelf`/`recvSelf` | Serijalizira `SHVs`? | Zaglavlje (`.h`) |
| :--- | :---: | :---: | :--- |
| `ConcentratedCurvatureBeamIntegration` | `REAL` | N/A (bez SHVs) | `element/forceBeamColumn/ConcentratedCurvatureBeamIntegration.h` |
| `DistHingeIntegration` | `REAL` | N/A (bez SHVs) | `element/forceBeamColumn/DistHingeIntegration.h` |
| `HingeEndpointBeamIntegration` | `REAL` | N/A (bez SHVs) | `element/forceBeamColumn/HingeEndpointBeamIntegration.h` |
| `HingeMidpointBeamIntegration` | `REAL` | N/A (bez SHVs) | `element/forceBeamColumn/HingeMidpointBeamIntegration.h` |
| `HingeRadauBeamIntegration` | `REAL` | N/A (bez SHVs) | `element/forceBeamColumn/HingeRadauBeamIntegration.h` |
| `HingeRadauTwoBeamIntegration` | `REAL` | N/A (bez SHVs) | `element/forceBeamColumn/HingeRadauTwoBeamIntegration.h` |
| `LowOrderBeamIntegration` | `REAL` | N/A (bez SHVs) | `element/forceBeamColumn/LowOrderBeamIntegration.h` |
| `RegularizedHingeIntegration` | `REAL` | N/A (bez SHVs) | `element/forceBeamColumn/RegularizedHingeIntegration.h` |

### 6.7. Damping (0 klasa)

*Nema klasa koje zadovoljavaju sva tri uvjeta.*

## 7. Potpuni popis SVIH klasa BEZ stvarnog `sendSelf`/`recvSelf` (103 klase)

### 7.1. UniaxialMaterial (19 klasa)

| Klasa | `sendSelf` | `recvSelf` | Sensitivity | Zaglavlje (`.h`) |
| :--- | :---: | :---: | :---: | :--- |
| `BarSlipMaterial` | `STUB_NEG` | `STUB_NEG` | `NONE` | `material/uniaxial/BarSlipMaterial.h` |
| `Bilinear` | `STUB_ZERO` | `STUB_ZERO` | `PARAM_ONLY` | `material/uniaxial/snap/Bilinear.h` |
| `CFSSSWP` | `STUB_NEG` | `STUB_NEG` | `NONE` | `material/uniaxial/CFSSSWP.h` |
| `CFSWSWP` | `STUB_NEG` | `STUB_NEG` | `NONE` | `material/uniaxial/CFSWSWP.h` |
| `CloughDamage` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `material/uniaxial/snap/CloughDamage.h` |
| `CloughHenry` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `material/uniaxial/snap/CloughHenry.h` |
| `ConcreteSakaiKawashima` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `material/uniaxial/ConcreteSakaiKawashima.h` |
| `Dodd_Restrepo` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `material/uniaxial/Dodd_Restrepo.h` |
| `ExternalUniaxialMaterial` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `material/uniaxial/ExternalUniaxialMaterial.h` |
| `NewUniaxialMaterial` | `STUB_NEG` | `STUB_NEG` | `NONE` | `material/uniaxial/NewUniaxialMaterial.h` |
| `Pinching` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `material/uniaxial/snap/Pinching.h` |
| `PinchingDamage` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `material/uniaxial/snap/PinchingDamage.h` |
| `PipeMaterial` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `material/uniaxial/PipeMaterial.h` |
| `PrestressedSteelMaterial` | `STUB_NEG` | `STUB_NEG` | `NONE` | `material/uniaxial/PrestressedSteelMaterial.h` |
| `ResilienceLow` | `STUB_NEG` | `STUB_NEG` | `NONE` | `material/uniaxial/ResilienceLow.h` |
| `ResilienceMaterialHR` | `REAL` | `STUB_NEG` | `NONE` | `material/uniaxial/ResilienceMaterialHR.h` |
| `ShearPanelMaterial` | `STUB_NEG` | `STUB_NEG` | `NONE` | `material/uniaxial/ShearPanelMaterial.h` |
| `SteelBRB` | `STUB_NEG` | `STUB_NEG` | `FULL_DDM` | `material/uniaxial/SteelBRB.h` |
| `WrapperUniaxialMaterial` | `STUB_NEG` | `STUB_NEG` | `NONE` | `material/uniaxial/WrapperUniaxialMaterial.h` |

### 7.2. NDMaterial (21 klasa)

| Klasa | `sendSelf` | `recvSelf` | Sensitivity | Zaglavlje (`.h`) |
| :--- | :---: | :---: | :---: | :--- |
| `ASDPlasticMaterial3D` | `STUB_WARN` | `STUB_WARN` | `PARAM_ONLY` | `material/nD/ASDPlasticMaterial3D/ASDPlasticMaterial3D.h` |
| `CapPlasticity` | `STUB_ZERO` | `STUB_ZERO` | `PARAM_ONLY` | `material/nD/CapPlasticity.h` |
| `ConcreteMcftNonLinear5` | `STUB_ZERO` | `STUB_ZERO` | `FULL_DDM` | `material/nD/ConcreteMcftNonLinear5.h` |
| `ConcreteMcftNonLinear7` | `STUB_ZERO` | `STUB_ZERO` | `FULL_DDM` | `material/nD/ConcreteMcftNonLinear7.h` |
| `ElasticCrossAnisotropic` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `material/nD/ElasticCrossAnisotropic.h` |
| `ElasticOrthotropicPlaneStress` | `STUB_NEG` | `STUB_NEG` | `NONE` | `material/nD/ElasticOrthotropicPlaneStress.h` |
| `ElasticPlaneStress` | `STUB_NEG` | `STUB_NEG` | `NONE` | `material/nD/ElasticPlaneStress.h` |
| `ExternalNDMaterial` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `material/nD/ExternalNDMaterial.h` |
| `J2CyclicBoundingSurface` | `STUB_ZERO` | `STUB_ZERO` | `PARAM_ONLY` | `material/nD/UWmaterials/J2CyclicBoundingSurface.h` |
| `J2CyclicBoundingSurface3D` | `INHERITED_STUB` | `INHERITED_STUB` | `PARAM_ONLY` | `material/nD/UWmaterials/J2CyclicBoundingSurface3D.h` |
| `J2CyclicBoundingSurfacePlaneStrain` | `INHERITED_STUB` | `INHERITED_STUB` | `PARAM_ONLY` | `material/nD/UWmaterials/J2CyclicBoundingSurfacePlaneStrain.h` |
| `LinearCap` | `STUB_ZERO` | `STUB_ZERO` | `FULL_DDM` | `material/nD/LinearCap.h` |
| `ManzariDafalias3DRO` | `INHERITED_STUB` | `INHERITED_STUB` | `PARAM_ONLY` | `material/nD/UWmaterials/ManzariDafalias3DRO.h` |
| `ManzariDafaliasPlaneStrainRO` | `INHERITED_STUB` | `INHERITED_STUB` | `PARAM_ONLY` | `material/nD/UWmaterials/ManzariDafaliasPlaneStrainRO.h` |
| `ManzariDafaliasRO` | `STUB_ZERO` | `STUB_ZERO` | `PARAM_ONLY` | `material/nD/UWmaterials/ManzariDafaliasRO.h` |
| `MaterialCMM` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `material/nD/matCMM/MaterialCMM.h` |
| `StressDensityModel` | `STUB_ZERO` | `STUB_ZERO` | `PARAM_ONLY` | `material/nD/stressDensityModel/StressDensityModel.h` |
| `UVCmultiaxial` | `STUB_WARN` | `STUB_WARN` | `NONE` | `material/nD/UVCmultiaxial.h` |
| `UVCplanestress` | `STUB_WARN` | `STUB_WARN` | `NONE` | `material/nD/UVCplanestress.h` |
| `VonPapaDamage` | `STUB_NEG` | `STUB_NEG` | `PARAM_ONLY` | `material/nD/VonPapaDamage.h` |
| `WrapperNDMaterial` | `STUB_NEG` | `STUB_NEG` | `NONE` | `material/nD/WrapperNDMaterial.h` |

### 7.3. SectionForceDeformation (7 klasa)

| Klasa | `sendSelf` | `recvSelf` | Sensitivity | Zaglavlje (`.h`) |
| :--- | :---: | :---: | :---: | :--- |
| `BiaxialHysteretic` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `material/section/BiaxialHysteretic.h` |
| `PipeSection` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `material/section/PipeSection.h` |
| `SoilFootingSection2d` | `STUB_NEG` | `STUB_NEG` | `NONE` | `material/section/yieldSurface/SoilFootingSection2d.h` |
| `WFFiberSection2d` | `STUB_NEG` | `STUB_NEG` | `FULL_DDM` | `material/section/WFFiberSection2d.h` |
| `WSection2d` | `STUB_NEG` | `STUB_NEG` | `NONE` | `material/section/WSection2d.h` |
| `YS_Section2D01` | `INHERITED_STUB` | `INHERITED_STUB` | `NONE` | `material/section/yieldSurface/YS_Section2D01.h` |
| `YS_Section2D02` | `INHERITED_STUB` | `INHERITED_STUB` | `NONE` | `material/section/yieldSurface/YS_Section2D02.h` |

### 7.4. Element (55 klasa)

| Klasa | `sendSelf` | `recvSelf` | Sensitivity | Zaglavlje (`.h`) |
| :--- | :---: | :---: | :---: | :--- |
| `AC3D8HexWithSensitivity` | `STUB_ZERO` | `STUB_ZERO` | `FULL_DDM` | `element/XMUelements/AC3D8HexWithSensitivity.h` |
| `ASI3D8QuadWithSensitivity` | `STUB_ZERO` | `STUB_ZERO` | `FULL_DDM` | `element/XMUelements/ASI3D8QuadWithSensitivity.h` |
| `AV3D4QuadWithSensitivity` | `STUB_ZERO` | `STUB_ZERO` | `FULL_DDM` | `element/XMUelements/AV3D4QuadWithSensitivity.h` |
| `BeamColumnJoint2d` | `STUB_NEG` | `STUB_NEG` | `NONE` | `element/joint/BeamColumnJoint2d.h` |
| `BeamColumnJoint3d` | `STUB_NEG` | `STUB_NEG` | `NONE` | `element/joint/BeamColumnJoint3d.h` |
| `BeamColumnwLHNMYS` | `STUB_NEG` | `STUB_NEG` | `PARAM_ONLY` | `element/LHMYS/BeamColumnwLHNMYS.h` |
| `CatenaryCable` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `element/catenaryCable/CatenaryCable.h` |
| `CurvedPipe` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `element/pipe/CurvedPipe.h` |
| `Elastic2dGNL` | `PARTIAL_WARN` | `PARTIAL_WARN` | `NONE` | `element/updatedLagrangianBeamColumn/Elastic2DGNL.h` |
| `ElasticForceBeamColumn2d` | `STUB_NEG` | `STUB_NEG` | `PARAM_ONLY` | `element/forceBeamColumn/ElasticForceBeamColumn2d.h` |
| `ElasticForceBeamColumn3d` | `STUB_NEG` | `STUB_NEG` | `PARAM_ONLY` | `element/forceBeamColumn/ElasticForceBeamColumn3d.h` |
| `ElasticForceBeamColumnWarping2d` | `STUB_NEG` | `STUB_NEG` | `PARAM_ONLY` | `element/forceBeamColumn/ElasticForceBeamColumnWarping2d.h` |
| `EmbeddedBeamInterfaceP` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `element/UWelements/EmbeddedBeamInterfaceP.h` |
| `EmbeddedEPBeamInterface` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `element/UWelements/EmbeddedEPBeamInterface.h` |
| `ExternalElement` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `element/ExternalElement.h` |
| `IGAKLShell` | `STUB_ZERO` | `STUB_ZERO` | `PARAM_ONLY` | `element/IGA/IGAKLShell.h` |
| `IGAKLShell_BendingStrip` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `element/IGA/IGAKLShell_BendingStrip.h` |
| `Inelastic2DYS01` | `INHERITED_STUB` | `INHERITED_STUB` | `NONE` | `element/updatedLagrangianBeamColumn/Inelastic2DYS01.h` |
| `Inelastic2DYS02` | `INHERITED_STUB` | `INHERITED_STUB` | `NONE` | `element/updatedLagrangianBeamColumn/Inelastic2DYS02.h` |
| `Inelastic2DYS03` | `INHERITED_STUB` | `INHERITED_STUB` | `NONE` | `element/updatedLagrangianBeamColumn/Inelastic2DYS03.h` |
| `Joint3D` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `element/joint/Joint3D.h` |
| `KikuchiBearing` | `STUB_NEG` | `STUB_NEG` | `NONE` | `element/HUelements/KikuchiBearing.h` |
| `MINI` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `element/PFEMElement/MINI.h` |
| `MixedBeamColumnAsym3d` | `STUB_WARN` | `STUB_WARN` | `NONE` | `element/mixedBeamColumn/MixedBeamColumnAsym3d.h` |
| `MultiFP2d` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `element/frictionBearing/MultiFP2d.h` |
| `MultipleNormalSpring` | `STUB_NEG` | `STUB_NEG` | `NONE` | `element/HUelements/MultipleNormalSpring.h` |
| `MultipleShearSpring` | `STUB_NEG` | `STUB_NEG` | `NONE` | `element/HUelements/MultipleShearSpring.h` |
| `NewElement` | `STUB_NEG` | `STUB_NEG` | `NONE` | `element/NewElement.h` |
| `PFEMContact2D` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `element/PFEMElement/PFEMContact2D.h` |
| `PFEMContact3D` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `element/PFEMElement/PFEMContact3D.h` |
| `PFEMElement2D` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `element/PFEMElement/PFEMElement2D.h` |
| `PFEMElement2DBubble` | `STUB_ZERO` | `STUB_ZERO` | `FULL_DDM` | `element/PFEMElement/PFEMElement2DBubble.h` |
| `PFEMElement2DCompressible` | `STUB_ZERO` | `STUB_ZERO` | `FULL_DDM` | `element/PFEMElement/PFEMElement2DCompressible.h` |
| `PFEMElement2DQuasi` | `STUB_ZERO` | `STUB_ZERO` | `DDM_PARTIAL` | `element/PFEMElement/PFEMElement2DQuasi.h` |
| `PFEMElement2Dmini` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `element/PFEMElement/PFEMElement2Dmini.h` |
| `PFEMElement3D` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `element/PFEMElement/PFEMElement3D.h` |
| `PFEMElement3DBubble` | `STUB_ZERO` | `STUB_ZERO` | `PARAM_ONLY` | `element/PFEMElement/PFEMElement3DBubble.h` |
| `PFEMElement3Dmini` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `element/PFEMElement/PFEMElement3Dmini.h` |
| `PML3DVISCOUS` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `element/PML/PML3DVISCOUS.h` |
| `PY_Macro2D` | `STUB_OTHER` | `STUB_NEG` | `NONE` | `element/pyMacro/PY_Macro2D.h` |
| `Pipe` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `element/pipe/Pipe.h` |
| `PlanarTruss` | `STUB_NEG` | `STUB_NEG` | `NONE` | `element/fmkPlanarTruss/PlanarTruss.h` |
| `QuadBeamEmbedContact` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `element/UWelements/QuadBeamEmbedContact.h` |
| `RockingBC` | `STUB_OTHER` | `STUB_OTHER` | `NONE` | `element/RockingBC/RockingBC.h` |
| `TFP_Bearing` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `element/frictionBearing/TFP_Bearing.h` |
| `TFP_Bearing2d` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `element/frictionBearing/TFP_Bearing2d.h` |
| `TPB1D` | `STUB_NEG` | `STUB_NEG` | `NONE` | `element/frictionBearing/TPB1D.h` |
| `TaylorHood2D` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `element/PFEMElement/TaylorHood2D.h` |
| `VS3D4QuadWithSensitivity` | `STUB_ZERO` | `STUB_ZERO` | `FULL_DDM` | `element/XMUelements/VS3D4QuadWithSensitivity.h` |
| `WheelRail` | `STUB_NEG` | `STUB_NEG` | `NONE` | `element/elasticBeamColumn/WheelRail.h` |
| `WrapperElement` | `PARTIAL_WARN` | `PARTIAL_WARN` | `NONE` | `element/WrapperElement.h` |
| `YamamotoBiaxialHDR` | `STUB_NEG` | `STUB_NEG` | `NONE` | `element/HUelements/YamamotoBiaxialHDR.h` |
| `ZeroLengthContactNTS2D` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `element/zeroLength/ZeroLengthContactNTS2D.h` |
| `ZeroLengthImpact3D` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `element/zeroLength/ZeroLengthImpact3D.h` |
| `ZeroLengthInterface2D` | `STUB_ZERO` | `STUB_ZERO` | `NONE` | `element/zeroLength/ZeroLengthInterface2D.h` |

### 7.5. CrdTransf (1 klasa)

| Klasa | `sendSelf` | `recvSelf` | Sensitivity | Zaglavlje (`.h`) |
| :--- | :---: | :---: | :---: | :--- |
| `BasicFrameTransf3d` | `MISSING` | `MISSING` | `NONE` | `coordTransformation/Frame/BasicFrameTransf.h` |

## 8. Potpuni popis SVIH klasa SA stvarnim `sendSelf`/`recvSelf` (526 klasa)

Legenda: `Broker` = prisutnost u `FEM_ObjectBrokerAllClasses.cpp`; `Sensitivity`: `FULL_DDM`, `PARAM_ONLY`, `DDM_PARTIAL`, `NONE`.

### 8.1. UniaxialMaterial (178 klasa)

| Klasa | `sendSelf`/`recvSelf` | Broker | Sensitivity | Zaglavlje (`.h`) |
| :--- | :---: | :---: | :---: | :--- |
| `APDFMD` | REAL | Da | `NONE` | `material/uniaxial/APDFMD.h` |
| `APDMD` | REAL | Da | `NONE` | `material/uniaxial/APDMD.h` |
| `APDVFD` | REAL | Da | `PARAM_ONLY` | `material/uniaxial/APDVFD.h` |
| `ASDConcrete1DMaterial` | REAL | Da | `PARAM_ONLY` | `material/uniaxial/ASDConcrete1DMaterial.h` |
| `ASDSteel1DMaterial` | REAL | Da | `PARAM_ONLY` | `material/uniaxial/ASDSteel1DMaterial.h` |
| `ASD_SMA_3K` | REAL | Da | `NONE` | `material/uniaxial/ASD_SMA_3K.h` |
| `AxialSp` | REAL | Da | `NONE` | `material/uniaxial/AxialSp.h` |
| `AxialSpHD` | REAL | Da | `NONE` | `material/uniaxial/AxialSpHD.h` |
| `BWBN` | REAL | Da | `NONE` | `material/uniaxial/BWBN.h` |
| `BackboneMaterial` | REAL | Da | `NONE` | `material/uniaxial/BackboneMaterial.h` |
| `Bilin` | REAL | Da | `NONE` | `material/uniaxial/Bilin.h` |
| `Bilin02` | REAL | **Ne** | `NONE` | `material/uniaxial/Bilin02.h` |
| `BilinearOilDamper` | REAL | Da | `PARAM_ONLY` | `material/uniaxial/BilinearOilDamper.h` |
| `Bond_SP01` | REAL | Da | `NONE` | `material/uniaxial/Bond_SP01.h` |
| `BoucWenInfill` | REAL | Da | `NONE` | `material/uniaxial/BoucWenInfill.h` |
| `BoucWenMaterial` | REAL | Da | `FULL_DDM` | `material/uniaxial/BoucWenMaterial.h` |
| `BoucWenOriginal` | REAL | Da | `NONE` | `material/uniaxial/BoucWenOriginal.h` |
| `BraceMaterial` | REAL | **Ne** | `NONE` | `material/uniaxial/BraceMaterial.h` |
| `CableMaterial` | REAL | Da | `NONE` | `material/uniaxial/CableMaterial.h` |
| `Cast` | REAL | Da | `NONE` | `material/uniaxial/Cast.h` |
| `Clough` | REAL | Da | `NONE` | `material/uniaxial/snap/Clough.h` |
| `Concrete01` | REAL | Da | `FULL_DDM` | `material/uniaxial/Concrete01.h` |
| `Concrete01WithSITC` | REAL | Da | `NONE` | `material/uniaxial/Concrete01WithSITC.h` |
| `Concrete02` | REAL | Da | `FULL_DDM` | `material/uniaxial/Concrete02.h` |
| `Concrete02IS` | REAL | Da | `FULL_DDM` | `material/uniaxial/Concrete02IS.h` |
| `Concrete02Thermal` | REAL | Da | `NONE` | `material/uniaxial/Concrete02Thermal.h` |
| `Concrete04` | REAL | Da | `NONE` | `material/uniaxial/Concrete04.h` |
| `Concrete05` | REAL | **Ne** | `NONE` | `material/uniaxial/Concrete05.h` |
| `Concrete06` | REAL | Da | `NONE` | `material/uniaxial/Concrete06.h` |
| `Concrete07` | REAL | Da | `NONE` | `material/uniaxial/Concrete07.h` |
| `ConcreteCM` | REAL | Da | `NONE` | `material/uniaxial/ConcreteCM.h` |
| `ConcreteD` | REAL | **Ne** | `NONE` | `material/uniaxial/ConcreteD.h` |
| `ConcreteECThermal` | REAL | Da | `NONE` | `material/uniaxial/ConcreteECThermal.h` |
| `ConcreteL01` | REAL | **Ne** | `NONE` | `material/nD/reinforcedConcretePlaneStress/ConcreteL01.h` |
| `ConcreteZ01` | REAL | **Ne** | `NONE` | `material/nD/reinforcedConcretePlaneStress/ConcreteZ01.h` |
| `ConcreteZBH_fitted` | REAL | **Ne** | `NONE` | `material/uniaxial/ConcreteZBH_fitted.h` |
| `ConcreteZBH_original` | REAL | **Ne** | `NONE` | `material/uniaxial/ConcreteZBH_original.h` |
| `ConcreteZBH_smoothed` | REAL | **Ne** | `NONE` | `material/uniaxial/ConcreteZBH_smoothed.h` |
| `ConcretewBeta` | REAL | Da | `NONE` | `material/uniaxial/ConcretewBeta.h` |
| `ConfinedConcrete01` | REAL | Da | `FULL_DDM` | `material/uniaxial/ConfinedConcrete01.h` |
| `ContinuumUniaxial` | REAL | Da | `FULL_DDM` | `material/uniaxial/ContinuumUniaxial.h` |
| `CoulombDamperMaterial` | REAL | **Ne** | `FULL_DDM` | `material/uniaxial/CoulombDamperMaterial.h` |
| `CreepShrinkageACI209` | REAL | Da | `NONE` | `material/uniaxial/CreepShrinkageACI209.h` |
| `DamperMaterial` | REAL | Da | `NONE` | `material/uniaxial/DamperMaterial.h` |
| `DegradingPinchedBW` | REAL | **Ne** | `NONE` | `material/uniaxial/DegradingPinchedBW.h` |
| `DoddRestr` | REAL | **Ne** | `NONE` | `material/uniaxial/DoddRestr.h` |
| `DowelType` | REAL | Da | `NONE` | `material/uniaxial/DowelType.h` |
| `DrainBilinearMaterial` | Naslijeđeno (DrainMaterial) | Da | `NONE` | `material/uniaxial/drain/DrainBilinearMaterial.h` |
| `DrainClough1Material` | Naslijeđeno (DrainMaterial) | Da | `NONE` | `material/uniaxial/drain/DrainClough1Material.h` |
| `DrainClough2Material` | Naslijeđeno (DrainMaterial) | Da | `NONE` | `material/uniaxial/drain/DrainClough2Material.h` |
| `DrainHardeningMaterial` | Naslijeđeno (DrainMaterial) | **Ne** | `NONE` | `material/uniaxial/drain/DrainHardeningMaterial.h` |
| `DrainMaterial` | REAL | **Ne** | `NONE` | `material/uniaxial/DrainMaterial.h` |
| `DrainPinch1Material` | Naslijeđeno (DrainMaterial) | Da | `NONE` | `material/uniaxial/drain/DrainPinch1Material.h` |
| `DuctileFracture` | REAL | Da | `NONE` | `material/uniaxial/DuctileFracture.h` |
| `ECC01` | REAL | **Ne** | `NONE` | `material/uniaxial/ECC01.h` |
| `ENTMaterial` | REAL | Da | `FULL_DDM` | `material/uniaxial/ENTMaterial.h` |
| `EPPGapMaterial` | REAL | Da | `FULL_DDM` | `material/uniaxial/EPPGapMaterial.h` |
| `Elastic2Material` | REAL | Da | `PARAM_ONLY` | `material/uniaxial/Elastic2Material.h` |
| `ElasticBDMaterial` | REAL | **Ne** | `FULL_DDM` | `material/uniaxial/ElasticBDMaterial.h` |
| `ElasticBilin` | REAL | Da | `PARAM_ONLY` | `material/uniaxial/ElasticBilin.h` |
| `ElasticMaterial` | REAL | Da | `FULL_DDM` | `material/uniaxial/ElasticMaterial.h` |
| `ElasticMaterialThermal` | REAL | Da | `FULL_DDM` | `material/uniaxial/ElasticMaterialThermal.h` |
| `ElasticMultiLinear` | REAL | Da | `PARAM_ONLY` | `material/uniaxial/ElasticMultiLinear.h` |
| `ElasticPPMaterial` | REAL | Da | `PARAM_ONLY` | `material/uniaxial/ElasticPPMaterial.h` |
| `ElasticPowerFunc` | REAL | Da | `NONE` | `material/uniaxial/ElasticPowerFunc.h` |
| `FRCC` | REAL | Da | `NONE` | `material/uniaxial/FRCC.h` |
| `FRPConfinedConcrete` | REAL | Da | `FULL_DDM` | `material/uniaxial/FRPConfinedConcrete.h` |
| `FRPConfinedConcrete02` | REAL | **Ne** | `NONE` | `material/uniaxial/FRPConfinedConcrete02.h` |
| `FatigueMaterial` | REAL | Da | `NONE` | `material/uniaxial/FatigueMaterial.h` |
| `FedeasBond1Material` | Naslijeđeno (FedeasMaterial) | Da | `NONE` | `material/uniaxial/fedeas/FedeasBond1Material.h` |
| `FedeasBond2Material` | Naslijeđeno (FedeasMaterial) | Da | `NONE` | `material/uniaxial/fedeas/FedeasBond2Material.h` |
| `FedeasConcr1Material` | Naslijeđeno (FedeasMaterial) | Da | `NONE` | `material/uniaxial/fedeas/FedeasConcr1Material.h` |
| `FedeasConcr2Material` | Naslijeđeno (FedeasMaterial) | Da | `NONE` | `material/uniaxial/fedeas/FedeasConcr2Material.h` |
| `FedeasConcr3Material` | Naslijeđeno (FedeasMaterial) | Da | `NONE` | `material/uniaxial/fedeas/FedeasConcr3Material.h` |
| `FedeasHardeningMaterial` | Naslijeđeno (FedeasMaterial) | Da | `NONE` | `material/uniaxial/fedeas/FedeasHardeningMaterial.h` |
| `FedeasHyster1Material` | Naslijeđeno (FedeasMaterial) | Da | `NONE` | `material/uniaxial/fedeas/FedeasHyster1Material.h` |
| `FedeasHyster2Material` | Naslijeđeno (FedeasMaterial) | Da | `NONE` | `material/uniaxial/fedeas/FedeasHyster2Material.h` |
| `FedeasSteel1Material` | Naslijeđeno (FedeasMaterial) | Da | `NONE` | `material/uniaxial/fedeas/FedeasSteel1Material.h` |
| `FedeasSteel2Material` | Naslijeđeno (FedeasMaterial) | Da | `NONE` | `material/uniaxial/fedeas/FedeasSteel2Material.h` |
| `FlagShapeMaterial` | REAL | **Ne** | `NONE` | `material/uniaxial/FlagShapeMaterial.h` |
| `FrictionSpringDamper` | REAL | Da | `NONE` | `material/uniaxial/FrictionSpringDamper.h` |
| `GMG_CyclicReinforcedConcrete` | REAL | Da | `NONE` | `material/uniaxial/GMG_CyclicReinforcedConcrete.h` |
| `GNGMaterial` | REAL | Da | `PARAM_ONLY` | `material/uniaxial/GNGMaterial.h` |
| `GPCConcrete01` | REAL | **Ne** | `NONE` | `material/uniaxial/GPCConcrete01.h` |
| `HardeningMaterial` | REAL | Da | `FULL_DDM` | `material/uniaxial/HardeningMaterial.h` |
| `HardeningMaterial2` | REAL | **Ne** | `FULL_DDM` | `material/uniaxial/HardeningMaterial2.h` |
| `Hertzdamp` | REAL | Da | `NONE` | `material/uniaxial/Hertzdamp.h` |
| `HookGap` | REAL | Da | `PARAM_ONLY` | `material/uniaxial/HookGap.h` |
| `HyperbolicGapMaterial` | REAL | Da | `NONE` | `material/uniaxial/HyperbolicGapMaterial.h` |
| `HystereticAsym` | REAL | Da | `FULL_DDM` | `material/uniaxial/HystereticAsym.h` |
| `HystereticMaterial` | REAL | Da | `PARAM_ONLY` | `material/uniaxial/HystereticMaterial.h` |
| `HystereticPoly` | REAL | Da | `FULL_DDM` | `material/uniaxial/HystereticPoly.h` |
| `HystereticSMMaterial` | REAL | Da | `PARAM_ONLY` | `material/uniaxial/HystereticSMMaterial.h` |
| `HystereticSmooth` | REAL | Da | `FULL_DDM` | `material/uniaxial/HystereticSmooth.h` |
| `IMKBilin` | REAL | Da | `NONE` | `material/uniaxial/IMKBilin.h` |
| `IMKPeakOriented` | REAL | Da | `NONE` | `material/uniaxial/IMKPeakOriented.h` |
| `IMKPinching` | REAL | Da | `NONE` | `material/uniaxial/IMKPinching.h` |
| `ImpactMaterial` | REAL | Da | `NONE` | `material/uniaxial/ImpactMaterial.h` |
| `InitStrainMaterial` | REAL | Da | `FULL_DDM` | `material/uniaxial/InitStrainMaterial.h` |
| `InitStressMaterial` | REAL | Da | `PARAM_ONLY` | `material/uniaxial/InitStressMaterial.h` |
| `JankowskiImpact` | REAL | Da | `NONE` | `material/uniaxial/JankowskiImpact.h` |
| `KikuchiAikenHDR` | REAL | Da | `NONE` | `material/uniaxial/KikuchiAikenHDR.h` |
| `KikuchiAikenLRB` | REAL | Da | `NONE` | `material/uniaxial/KikuchiAikenLRB.h` |
| `LimitStateMaterial` | REAL | Da | `PARAM_ONLY` | `material/uniaxial/limitState/LimitStateMaterial.h` |
| `Masonry` | REAL | **Ne** | `NONE` | `material/uniaxial/Masonry.h` |
| `Masonryt` | REAL | **Ne** | `NONE` | `material/uniaxial/Masonryt.h` |
| `Maxwell` | REAL | Da | `NONE` | `material/uniaxial/Maxwell.h` |
| `MinMaxMaterial` | REAL | Da | `FULL_DDM` | `material/uniaxial/MinMaxMaterial.h` |
| `ModIMKPeakOriented` | REAL | Da | `NONE` | `material/uniaxial/ModIMKPeakOriented.h` |
| `ModIMKPeakOriented02` | REAL | **Ne** | `NONE` | `material/uniaxial/ModIMKPeakOriented02.h` |
| `ModIMKPinching` | REAL | **Ne** | `NONE` | `material/uniaxial/ModIMKPinching.h` |
| `ModIMKPinching02` | REAL | **Ne** | `NONE` | `material/uniaxial/ModIMKPinching02.h` |
| `MultiLinear` | REAL | **Ne** | `PARAM_ONLY` | `material/uniaxial/MultiLinear.h` |
| `MultiplierMaterial` | REAL | Da | `FULL_DDM` | `material/uniaxial/MultiplierMaterial.h` |
| `Neoprene` | REAL | **Ne** | `NONE` | `material/uniaxial/Neoprene.h` |
| `OOHystereticMaterial` | REAL | Da | `NONE` | `material/uniaxial/OOHystereticMaterial.h` |
| `OriginCentered` | REAL | Da | `NONE` | `material/uniaxial/OriginCentered.h` |
| `ParallelMaterial` | REAL | Da | `FULL_DDM` | `material/uniaxial/ParallelMaterial.h` |
| `PathIndependentMaterial` | REAL | Da | `FULL_DDM` | `material/uniaxial/PathIndependentMaterial.h` |
| `PenaltyMaterial` | REAL | Da | `FULL_DDM` | `material/uniaxial/PenaltyMaterial.h` |
| `Pinching4Material` | REAL | Da | `PARAM_ONLY` | `material/uniaxial/Pinching4Material.h` |
| `PinchingLimitStateMaterial` | REAL | **Ne** | `NONE` | `material/uniaxial/limitState/PinchingLimitStateMaterial.h` |
| `PlasticDamageMaterial` | Naslijeđeno (FedeasMaterial) | **Ne** | `NONE` | `material/uniaxial/fedeas/PlasticDamageMaterial.h` |
| `PyLiq1` | REAL | Da | `PARAM_ONLY` | `material/uniaxial/PY/PyLiq1.h` |
| `PySimple1` | REAL | Da | `NONE` | `material/uniaxial/PY/PySimple1.h` |
| `PySimple2` | REAL | Da | `NONE` | `material/uniaxial/PY/PySimple2.h` |
| `PySimple3` | REAL | **Ne** | `NONE` | `material/uniaxial/PY/PySimple3.h` |
| `QbSandCPT` | REAL | Da | `NONE` | `material/uniaxial/QbSandCPT.h` |
| `QzLiq1` | REAL | Da | `PARAM_ONLY` | `material/uniaxial/PY/QzLiq1.h` |
| `QzSimple1` | REAL | Da | `NONE` | `material/uniaxial/PY/QzSimple1.h` |
| `QzSimple2` | REAL | Da | `NONE` | `material/uniaxial/PY/QzSimple2.h` |
| `RambergOsgoodSteel` | REAL | Da | `NONE` | `material/uniaxial/RambergOsgoodSteel.h` |
| `Ratchet` | REAL | Da | `NONE` | `material/uniaxial/Ratchet.h` |
| `ReinforcingSteel` | REAL | Da | `NONE` | `material/uniaxial/ReinforcingSteel.h` |
| `SAWSMaterial` | REAL | Da | `NONE` | `material/uniaxial/SAWSMaterial.h` |
| `SLModel` | REAL | Da | `NONE` | `material/uniaxial/SLModel.h` |
| `SMAMaterial` | REAL | **Ne** | `NONE` | `material/uniaxial/SMAMaterial.h` |
| `SPSW02` | REAL | Da | `NONE` | `material/uniaxial/SPSW02.h` |
| `SecantConcrete` | REAL | **Ne** | `FULL_DDM` | `material/uniaxial/SecantConcrete.h` |
| `SelfCenteringMaterial` | REAL | Da | `NONE` | `material/uniaxial/SelfCenteringMaterial.h` |
| `SeriesMaterial` | REAL | Da | `NONE` | `material/uniaxial/SeriesMaterial.h` |
| `SimpleFractureMaterial` | REAL | Da | `PARAM_ONLY` | `material/uniaxial/SimpleFractureMaterial.h` |
| `SmoothPSConcrete` | REAL | **Ne** | `FULL_DDM` | `material/uniaxial/SmoothPSConcrete.h` |
| `StainlessECThermal` | REAL | Da | `DDM_PARTIAL` | `material/uniaxial/StainlessECThermal.h` |
| `Steel01` | REAL | Da | `FULL_DDM` | `material/uniaxial/Steel01.h` |
| `Steel01Thermal` | REAL | Da | `FULL_DDM` | `material/uniaxial/Steel01Thermal.h` |
| `Steel02` | REAL | Da | `FULL_DDM` | `material/uniaxial/Steel02.h` |
| `Steel02Fatigue` | REAL | **Ne** | `NONE` | `material/uniaxial/Steel02Fatigue.h` |
| `Steel02Thermal` | REAL | Da | `NONE` | `material/uniaxial/Steel02Thermal.h` |
| `Steel03` | REAL | **Ne** | `NONE` | `material/uniaxial/Steel03.h` |
| `Steel2` | REAL | Da | `NONE` | `material/uniaxial/Steel2.h` |
| `Steel4` | REAL | Da | `NONE` | `material/uniaxial/Steel4.h` |
| `SteelDRC` | REAL | Da | `NONE` | `material/uniaxial/SteelDRC.h` |
| `SteelECThermal` | REAL | Da | `FULL_DDM` | `material/uniaxial/SteelECThermal.h` |
| `SteelFractureDI` | REAL | Da | `NONE` | `material/uniaxial/SteelFractureDI.h` |
| `SteelMP` | REAL | **Ne** | `FULL_DDM` | `material/uniaxial/SteelMP.h` |
| `SteelMPF` | REAL | Da | `NONE` | `material/uniaxial/SteelMPF.h` |
| `SteelZ01` | REAL | **Ne** | `NONE` | `material/nD/reinforcedConcretePlaneStress/SteelZ01.h` |
| `TDConcrete` | REAL | Da | `NONE` | `material/uniaxial/TDConcrete.h` |
| `TDConcreteEXP` | REAL | Da | `NONE` | `material/uniaxial/TDConcreteEXP.h` |
| `TDConcreteMC10` | REAL | Da | `NONE` | `material/uniaxial/TDConcreteMC10.h` |
| `TDConcreteMC10NL` | REAL | Da | `NONE` | `material/uniaxial/TDConcreteMC10NL.h` |
| `TDConcreteNL` | REAL | Da | `NONE` | `material/uniaxial/TDConcreteNL.h` |
| `TendonL01` | REAL | **Ne** | `NONE` | `material/nD/reinforcedConcretePlaneStress/TendonL01.h` |
| `TensionOnlyMaterial` | REAL | Da | `FULL_DDM` | `material/uniaxial/TensionOnlyMaterial.h` |
| `Trilinwp` | REAL | **Ne** | `NONE` | `material/uniaxial/Trilinwp.h` |
| `Trilinwp2` | REAL | **Ne** | `NONE` | `material/uniaxial/Trilinwp2.h` |
| `TzLiq1` | REAL | Da | `PARAM_ONLY` | `material/uniaxial/PY/TzLiq1.h` |
| `TzSandCPT` | REAL | Da | `NONE` | `material/uniaxial/TzSandCPT.h` |
| `TzSimple1` | REAL | Da | `NONE` | `material/uniaxial/PY/TzSimple1.h` |
| `TzSimple2` | REAL | Da | `NONE` | `material/uniaxial/PY/TzSimple2.h` |
| `UVCuniaxial` | REAL | Da | `NONE` | `material/uniaxial/UVCuniaxial.h` |
| `UniaxialJ2Plasticity` | REAL | **Ne** | `FULL_DDM` | `material/uniaxial/UniaxialJ2Plasticity.h` |
| `ViscoelasticGap` | REAL | Da | `NONE` | `material/uniaxial/ViscoelasticGap.h` |
| `ViscousDamper` | REAL | Da | `PARAM_ONLY` | `material/uniaxial/ViscousDamper.h` |
| `ViscousMaterial` | REAL | Da | `PARAM_ONLY` | `material/uniaxial/ViscousMaterial.h` |
| `pyUCLA` | REAL | **Ne** | `NONE` | `material/uniaxial/pyUCLA.h` |
| `trilinwpd` | REAL | **Ne** | `NONE` | `material/uniaxial/Trilinwpd.h` |

### 8.2. NDMaterial (108 klasa)

| Klasa | `sendSelf`/`recvSelf` | Broker | Sensitivity | Zaglavlje (`.h`) |
| :--- | :---: | :---: | :---: | :--- |
| `ASDConcrete3DMaterial` | REAL | Da | `PARAM_ONLY` | `material/nD/ASDConcrete3DMaterial.h` |
| `AcousticMedium` | REAL | **Ne** | `FULL_DDM` | `material/nD/AcousticMedium.h` |
| `BeamFiberMaterial` | REAL | **Ne** | `FULL_DDM` | `material/nD/BeamFiberMaterial.h` |
| `BeamFiberMaterial2d` | REAL | **Ne** | `FULL_DDM` | `material/nD/BeamFiberMaterial2d.h` |
| `BeamFiberMaterial2dPS` | REAL | **Ne** | `FULL_DDM` | `material/nD/BeamFiberMaterial2dPS.h` |
| `BoundingCamClay` | REAL | Da | `PARAM_ONLY` | `material/nD/UWmaterials/BoundingCamClay.h` |
| `BoundingCamClay3D` | Naslijeđeno (BoundingCamClay) | Da | `PARAM_ONLY` | `material/nD/UWmaterials/BoundingCamClay3D.h` |
| `BoundingCamClayPlaneStrain` | Naslijeđeno (BoundingCamClay) | Da | `PARAM_ONLY` | `material/nD/UWmaterials/BoundingCamClayPlaneStrain.h` |
| `ConcreteS` | REAL | Da | `NONE` | `material/nD/ConcreteS.h` |
| `ContactMaterial2D` | REAL | Da | `PARAM_ONLY` | `material/nD/UWmaterials/ContactMaterial2D.h` |
| `ContactMaterial3D` | REAL | Da | `PARAM_ONLY` | `material/nD/UWmaterials/ContactMaterial3D.h` |
| `CycLiqCP` | REAL | **Ne** | `PARAM_ONLY` | `material/nD/CycLiqCP.h` |
| `CycLiqCP3D` | REAL | Da | `PARAM_ONLY` | `material/nD/CycLiqCP3D.h` |
| `CycLiqCPPlaneStrain` | REAL | Da | `PARAM_ONLY` | `material/nD/CycLiqCPPlaneStrain.h` |
| `CycLiqCPSP` | REAL | **Ne** | `PARAM_ONLY` | `material/nD/CycLiqCPSP.h` |
| `CycLiqCPSP3D` | REAL | Da | `PARAM_ONLY` | `material/nD/CycLiqCPSP3D.h` |
| `CycLiqCPSPPlaneStrain` | REAL | Da | `PARAM_ONLY` | `material/nD/CycLiqCPSPPlaneStrain.h` |
| `DruckerPrager` | REAL | **Ne** | `PARAM_ONLY` | `material/nD/UWmaterials/DruckerPrager.h` |
| `DruckerPrager3D` | Naslijeđeno (DruckerPrager) | Da | `PARAM_ONLY` | `material/nD/UWmaterials/DruckerPrager3D.h` |
| `DruckerPrager3DThermal` | Naslijeđeno (DruckerPragerThermal) | **Ne** | `PARAM_ONLY` | `material/nD/DruckerPrager3DThermal.h` |
| `DruckerPragerPlaneStrain` | Naslijeđeno (DruckerPrager) | Da | `PARAM_ONLY` | `material/nD/UWmaterials/DruckerPragerPlaneStrain.h` |
| `DruckerPragerThermal` | REAL | **Ne** | `PARAM_ONLY` | `material/nD/DruckerPragerThermal.h` |
| `ElasticIsotropic3DThermal` | REAL | **Ne** | `PARAM_ONLY` | `material/nD/ElasticIsotropic3DThermal.h` |
| `ElasticIsotropicAxiSymm` | Naslijeđeno (ElasticIsotropicMaterial) | Da | `PARAM_ONLY` | `material/nD/ElasticIsotropicAxiSymm.h` |
| `ElasticIsotropicBeamFiber` | Naslijeđeno (ElasticIsotropicMaterial) | Da | `FULL_DDM` | `material/nD/ElasticIsotropicBeamFiber.h` |
| `ElasticIsotropicBeamFiber2d` | Naslijeđeno (ElasticIsotropicMaterial) | Da | `FULL_DDM` | `material/nD/ElasticIsotropicBeamFiber2d.h` |
| `ElasticIsotropicMaterial` | REAL | **Ne** | `PARAM_ONLY` | `material/nD/ElasticIsotropicMaterial.h` |
| `ElasticIsotropicMaterialThermal` | REAL | **Ne** | `PARAM_ONLY` | `material/nD/ElasticIsotropicMaterialThermal.h` |
| `ElasticIsotropicPlaneStrain2D` | REAL | Da | `PARAM_ONLY` | `material/nD/ElasticIsotropicPlaneStrain2D.h` |
| `ElasticIsotropicPlaneStress2D` | REAL | Da | `PARAM_ONLY` | `material/nD/ElasticIsotropicPlaneStress2D.h` |
| `ElasticIsotropicPlateFiber` | Naslijeđeno (ElasticIsotropicMaterial) | Da | `PARAM_ONLY` | `material/nD/ElasticIsotropicPlateFiber.h` |
| `ElasticIsotropicThreeDimensional` | REAL | Da | `FULL_DDM` | `material/nD/ElasticIsotropicThreeDimensional.h` |
| `ElasticOrthotropicMaterial` | REAL | **Ne** | `PARAM_ONLY` | `material/nD/ElasticOrthotropicMaterial.h` |
| `ElasticOrthotropicThreeDimensional` | REAL | Da | `FULL_DDM` | `material/nD/ElasticOrthotropicThreeDimensional.h` |
| `FAFourSteelPCPlaneStress` | REAL | **Ne** | `NONE` | `material/nD/reinforcedConcretePlaneStress/FAFourSteelPCPlaneStress.h` |
| `FAFourSteelRCPlaneStress` | REAL | **Ne** | `NONE` | `material/nD/reinforcedConcretePlaneStress/FAFourSteelRCPlaneStress.h` |
| `FAM_CS` | REAL | **Ne** | `NONE` | `material/nD/FAM_CS.h` |
| `FAPrestressedConcretePlaneStress` | REAL | **Ne** | `NONE` | `material/nD/reinforcedConcretePlaneStress/FAPrestressedConcretePlaneStress.h` |
| `FAReinforcedConcretePlaneStress` | REAL | **Ne** | `NONE` | `material/nD/reinforcedConcretePlaneStress/FAReinforcedConcretePlaneStress.h` |
| `FSAM` | REAL | **Ne** | `NONE` | `material/nD/FSAM.h` |
| `FeapMaterial` | REAL | **Ne** | `NONE` | `material/nD/FeapMaterial.h` |
| `FeapMaterial01` | Naslijeđeno (FeapMaterial) | **Ne** | `NONE` | `material/nD/feap/FeapMaterial01.h` |
| `FeapMaterial02` | Naslijeđeno (FeapMaterial) | **Ne** | `NONE` | `material/nD/feap/FeapMaterial02.h` |
| `FeapMaterial03` | Naslijeđeno (FeapMaterial) | Da | `NONE` | `material/nD/feap/FeapMaterial03.h` |
| `FluidSolidPorousMaterial` | REAL | Da | `PARAM_ONLY` | `material/nD/soil/FluidSolidPorousMaterial.h` |
| `IncrementalElasticIsotropicThreeDimensional` | REAL | **Ne** | `FULL_DDM` | `material/nD/IncrementalElasticIsotropicThreeDimensional.h` |
| `InitStrainNDMaterial` | REAL | Da | `PARAM_ONLY` | `material/nD/InitStrainNDMaterial.h` |
| `InitStressNDMaterial` | REAL | Da | `PARAM_ONLY` | `material/nD/InitStressNDMaterial.h` |
| `InitialStateAnalysisWrapper` | REAL | Da | `PARAM_ONLY` | `material/nD/UWmaterials/InitialStateAnalysisWrapper.h` |
| `J2AxiSymm` | REAL | Da | `PARAM_ONLY` | `material/nD/J2AxiSymm.h` |
| `J2BeamFiber2d` | REAL | Da | `FULL_DDM` | `material/nD/J2BeamFiber2d.h` |
| `J2BeamFiber3d` | REAL | Da | `FULL_DDM` | `material/nD/J2BeamFiber3d.h` |
| `J2PlaneStrain` | REAL | Da | `PARAM_ONLY` | `material/nD/J2PlaneStrain.h` |
| `J2PlaneStress` | REAL | Da | `PARAM_ONLY` | `material/nD/J2PlaneStress.h` |
| `J2Plasticity` | REAL | **Ne** | `PARAM_ONLY` | `material/nD/J2Plasticity.h` |
| `J2PlasticityThermal` | REAL | **Ne** | `NONE` | `material/nD/J2PlasticityThermal.h` |
| `J2PlateFiber` | REAL | Da | `PARAM_ONLY` | `material/nD/J2PlateFiber.h` |
| `J2PlateFibre` | REAL | Da | `FULL_DDM` | `material/nD/J2PlateFibre.h` |
| `J2ThreeDimensional` | Naslijeđeno (J2Plasticity) | Da | `PARAM_ONLY` | `material/nD/J2ThreeDimensional.h` |
| `J2ThreeDimensionalThermal` | Naslijeđeno (J2PlasticityThermal) | **Ne** | `NONE` | `material/nD/J2ThreeDimensionalThermal.h` |
| `LinearElasticGGmax` | REAL | Da | `PARAM_ONLY` | `material/nD/UWmaterials/LinearElasticGGmax.h` |
| `ManzariDafalias` | REAL | Da | `PARAM_ONLY` | `material/nD/UWmaterials/ManzariDafalias.h` |
| `ManzariDafalias3D` | Naslijeđeno (ManzariDafalias) | Da | `PARAM_ONLY` | `material/nD/UWmaterials/ManzariDafalias3D.h` |
| `ManzariDafaliasPlaneStrain` | Naslijeđeno (ManzariDafalias) | Da | `PARAM_ONLY` | `material/nD/UWmaterials/ManzariDafaliasPlaneStrain.h` |
| `MinMaxNDMaterial` | REAL | Da | `PARAM_ONLY` | `material/nD/MinMaxNDMaterial.h` |
| `MultiYieldSurfaceClay` | REAL | **Ne** | `FULL_DDM` | `material/nD/soil/MultiYieldSurfaceClay.h` |
| `MultiaxialCyclicPlasticity` | REAL | **Ne** | `NONE` | `material/nD/cyclicSoil/MultiaxialCyclicPlasticity.h` |
| `MultiaxialCyclicPlasticity3D` | Naslijeđeno (MultiaxialCyclicPlasticity) | **Ne** | `NONE` | `material/nD/cyclicSoil/MultiaxialCyclicPlasticity3D.h` |
| `MultiaxialCyclicPlasticityAxiSymm` | Naslijeđeno (MultiaxialCyclicPlasticity) | **Ne** | `NONE` | `material/nD/cyclicSoil/MultiaxialCyclicPlasticityAxiSymm.h` |
| `MultiaxialCyclicPlasticityPlaneStrain` | Naslijeđeno (MultiaxialCyclicPlasticity) | **Ne** | `NONE` | `material/nD/cyclicSoil/MultiaxialCyclicPlasticityPlaneStrain.h` |
| `OrthotropicMaterial` | REAL | Da | `PARAM_ONLY` | `material/nD/OrthotropicMaterial.h` |
| `OrthotropicRotatingAngleConcreteT2DMaterial01` | REAL | Da | `NONE` | `material/nD/OrthotropicRotatingAngleConcreteT2DMaterial01/OrthotropicRotatingAngleConcreteT2DMaterial01.h` |
| `PM4Sand` | REAL | Da | `PARAM_ONLY` | `material/nD/UWmaterials/PM4Sand.h` |
| `PM4Silt` | REAL | Da | `PARAM_ONLY` | `material/nD/UWmaterials/PM4Silt.h` |
| `Parallel3DMaterial` | REAL | Da | `PARAM_ONLY` | `material/nD/Parallel3DMaterial.h` |
| `PlaneStrainMaterial` | REAL | Da | `PARAM_ONLY` | `material/nD/PlaneStrainMaterial.h` |
| `PlaneStressLayeredMaterial` | REAL | Da | `PARAM_ONLY` | `material/nD/PlaneStressLayeredMaterial.h` |
| `PlaneStressMaterial` | REAL | Da | `FULL_DDM` | `material/nD/PlaneStressMaterial.h` |
| `PlaneStressRebarMaterial` | REAL | Da | `PARAM_ONLY` | `material/nD/PlaneStressRebarMaterial.h` |
| `PlaneStressSimplifiedJ2` | REAL | Da | `NONE` | `material/nD/PlaneStressSimplifiedJ2.h` |
| `PlaneStressUserMaterial` | REAL | Da | `NONE` | `material/nD/PlaneStressUserMaterial.h` |
| `PlasticDamageConcrete3d` | REAL | Da | `NONE` | `material/nD/PlasticDamageConcrete3d.h` |
| `PlasticDamageConcretePlaneStress` | REAL | Da | `NONE` | `material/nD/PlasticDamageConcretePlaneStress.h` |
| `PlasticDamageConcretePlaneStressThermal` | REAL | **Ne** | `NONE` | `material/nD/PlasticDamageConcretePlaneStressThermal.h` |
| `PlateFiberMaterial` | REAL | Da | `FULL_DDM` | `material/nD/PlateFiberMaterial.h` |
| `PlateFiberMaterialThermal` | REAL | **Ne** | `PARAM_ONLY` | `material/nD/PlateFiberMaterialThermal.h` |
| `PlateFromPlaneStressMaterial` | REAL | Da | `PARAM_ONLY` | `material/nD/PlateFromPlaneStressMaterial.h` |
| `PlateFromPlaneStressMaterialThermal` | REAL | **Ne** | `PARAM_ONLY` | `material/nD/PlateFromPlaneStressMaterialThermal.h` |
| `PlateRebarMaterial` | REAL | Da | `PARAM_ONLY` | `material/nD/PlateRebarMaterial.h` |
| `PlateRebarMaterialThermal` | REAL | **Ne** | `PARAM_ONLY` | `material/nD/PlateRebarMaterialThermal.h` |
| `PressureDependMultiYield` | REAL | Da | `PARAM_ONLY` | `material/nD/soil/PressureDependMultiYield.h` |
| `PressureDependMultiYield02` | REAL | Da | `PARAM_ONLY` | `material/nD/soil/PressureDependMultiYield02.h` |
| `PressureDependMultiYield03` | REAL | Da | `PARAM_ONLY` | `material/nD/soil/PressureDependMultiYield03.h` |
| `PressureDependentElastic3D` | REAL | **Ne** | `PARAM_ONLY` | `material/nD/PressureDependentElastic3D.h` |
| `PressureIndependMultiYield` | REAL | Da | `PARAM_ONLY` | `material/nD/soil/PressureIndependMultiYield.h` |
| `PrestressedConcretePlaneStress` | REAL | **Ne** | `NONE` | `material/nD/reinforcedConcretePlaneStress/PrestressedConcretePlaneStress.h` |
| `RAFourSteelPCPlaneStress` | REAL | **Ne** | `NONE` | `material/nD/reinforcedConcretePlaneStress/RAFourSteelPCPlaneStress.h` |
| `RAFourSteelRCPlaneStress` | REAL | **Ne** | `NONE` | `material/nD/reinforcedConcretePlaneStress/RAFourSteelRCPlaneStress.h` |
| `ReinforcedConcretePlaneStress` | REAL | **Ne** | `NONE` | `material/nD/reinforcedConcretePlaneStress/ReinforcedConcretePlaneStress.h` |
| `SAniSandMS` | REAL | Da | `PARAM_ONLY` | `material/nD/UANDESmaterials/SAniSandMS.h` |
| `SAniSandMS3D` | Naslijeđeno (SAniSandMS) | Da | `PARAM_ONLY` | `material/nD/UANDESmaterials/SAniSandMS3D.h` |
| `SAniSandMSPlaneStrain` | Naslijeđeno (SAniSandMS) | Da | `PARAM_ONLY` | `material/nD/UANDESmaterials/SAniSandMSPlaneStrain.h` |
| `Series3DMaterial` | REAL | Da | `PARAM_ONLY` | `material/nD/Series3DMaterial.h` |
| `SimplifiedJ2` | REAL | Da | `NONE` | `material/nD/SimplifiedJ2.h` |
| `SmearedSteelDoubleLayerT2DMaterial01` | REAL | Da | `NONE` | `material/nD/SmearedSteelDoubleLayerT2DMaterial01/SmearedSteelDoubleLayerT2DMaterial01.h` |
| `StressDensityModel2D` | REAL | **Ne** | `PARAM_ONLY` | `material/nD/stressDensityModel/StressDensityModel2D.h` |
| `StressDensityModel3D` | REAL | **Ne** | `PARAM_ONLY` | `material/nD/stressDensityModel/StressDensityModel3D.h` |
| `stressDensity` | REAL | Da | `PARAM_ONLY` | `material/nD/stressDensityModel/stressDensity.h` |

### 8.3. SectionForceDeformation (39 klasa)

| Klasa | `sendSelf`/`recvSelf` | Broker | Sensitivity | Zaglavlje (`.h`) |
| :--- | :---: | :---: | :---: | :--- |
| `ASDCoupledHinge3D` | REAL | **Ne** | `NONE` | `material/section/ASDCoupledHinge3D.h` |
| `Bidirectional` | REAL | Da | `NONE` | `material/section/Bidirectional.h` |
| `DoubleMembranePlateFiberSection` | REAL | Da | `PARAM_ONLY` | `material/section/DoubleMembranePlateFiberSection.h` |
| `ElasticBDShearSection2d` | REAL | Da | `FULL_DDM` | `material/section/ElasticBDShearSection2d.h` |
| `ElasticMembranePlateSection` | REAL | Da | `PARAM_ONLY` | `material/section/ElasticMembranePlateSection.h` |
| `ElasticMembraneSection` | REAL | Da | `NONE` | `material/section/LayeredMembraneSection/ElasticMembraneSection.h` |
| `ElasticPlateSection` | REAL | Da | `NONE` | `material/section/ElasticPlateSection.h` |
| `ElasticSection2d` | REAL | Da | `FULL_DDM` | `material/section/ElasticSection2d.h` |
| `ElasticSection3d` | REAL | Da | `FULL_DDM` | `material/section/ElasticSection3d.h` |
| `ElasticShearSection2d` | REAL | Da | `FULL_DDM` | `material/section/ElasticShearSection2d.h` |
| `ElasticShearSection3d` | REAL | Da | `FULL_DDM` | `material/section/ElasticShearSection3d.h` |
| `ElasticTubeSection3d` | REAL | Da | `FULL_DDM` | `material/section/ElasticTubeSection3d.h` |
| `ElasticWarpingShearSection2d` | REAL | Da | `FULL_DDM` | `material/section/ElasticWarpingShearSection2d.h` |
| `Elliptical2` | REAL | Da | `FULL_DDM` | `material/section/Elliptical2.h` |
| `FiberSection` | REAL | Da | `NONE` | `material/section/FiberSection.h` |
| `FiberSection2d` | REAL | Da | `FULL_DDM` | `material/section/FiberSection2d.h` |
| `FiberSection2dInt` | REAL | **Ne** | `NONE` | `element/dispBeamColumnInt/FiberSection2dInt.h` |
| `FiberSection2dThermal` | REAL | Da | `FULL_DDM` | `material/section/FiberSection2dThermal.h` |
| `FiberSection3d` | REAL | Da | `FULL_DDM` | `material/section/FiberSection3d.h` |
| `FiberSection3dThermal` | REAL | Da | `FULL_DDM` | `material/section/FiberSection3dThermal.h` |
| `FiberSectionAsym3d` | REAL | Da | `FULL_DDM` | `material/section/FiberSectionAsym3d.h` |
| `FiberSectionGJ` | REAL | **Ne** | `PARAM_ONLY` | `material/section/FiberSectionGJ.h` |
| `FiberSectionGJThermal` | REAL | **Ne** | `PARAM_ONLY` | `material/section/FiberSectionGJThermal.h` |
| `FiberSectionWarping3d` | REAL | Da | `FULL_DDM` | `material/section/FiberSectionWarping3d.h` |
| `GenericSection1d` | REAL | Da | `FULL_DDM` | `material/section/GenericSection1d.h` |
| `GenericSectionNd` | REAL | Da | `NONE` | `material/section/GenericSectionNd.h` |
| `Isolator2spring` | REAL | Da | `NONE` | `material/section/Isolator2spring.h` |
| `LayeredMembraneSection` | REAL | Da | `NONE` | `material/section/LayeredMembraneSection/LayeredMembraneSection.h` |
| `LayeredShellFiberSection` | REAL | Da | `PARAM_ONLY` | `material/section/LayeredShellFiberSection.h` |
| `LayeredShellFiberSectionThermal` | REAL | **Ne** | `PARAM_ONLY` | `material/section/LayeredShellFiberSectionThermal.h` |
| `MembranePlateFiberSection` | REAL | Da | `PARAM_ONLY` | `material/section/MembranePlateFiberSection.h` |
| `MembranePlateFiberSectionThermal` | REAL | **Ne** | `PARAM_ONLY` | `material/section/MembranePlateFiberSectionThermal.h` |
| `NDFiberSection2d` | REAL | Da | `FULL_DDM` | `material/section/NDFiberSection2d.h` |
| `NDFiberSection3d` | REAL | Da | `FULL_DDM` | `material/section/NDFiberSection3d.h` |
| `NDFiberSectionWarping2d` | REAL | Da | `FULL_DDM` | `material/section/NDFiberSectionWarping2d.h` |
| `ParallelSection` | REAL | Da | `FULL_DDM` | `material/section/ParallelSection.h` |
| `ReinforcedConcreteLayeredMembraneSection` | REAL | Da | `NONE` | `material/section/LayeredMembraneSection/ReinforcedConcreteLayeredMembraneSection.h` |
| `SectionAggregator` | REAL | Da | `FULL_DDM` | `material/section/SectionAggregator.h` |
| `TimoshenkoSection3d` | REAL | **Ne** | `PARAM_ONLY` | `material/section/TimoshenkoSection3d.h` |

### 8.4. Element (167 klasa)

| Klasa | `sendSelf`/`recvSelf` | Broker | Sensitivity | Zaglavlje (`.h`) |
| :--- | :---: | :---: | :---: | :--- |
| `ASDAbsorbingBoundary2D` | REAL | Da | `PARAM_ONLY` | `element/absorbentBoundaries/ASDAbsorbingBoundary2D.h` |
| `ASDAbsorbingBoundary3D` | REAL | Da | `PARAM_ONLY` | `element/absorbentBoundaries/ASDAbsorbingBoundary3D.h` |
| `ASDEmbeddedNodeElement` | REAL | Da | `NONE` | `element/CEqElement/ASDEmbeddedNodeElement.h` |
| `ASDShellQ4` | REAL | Da | `PARAM_ONLY` | `element/shell/ASDShellQ4.h` |
| `ASDShellT3` | REAL | Da | `PARAM_ONLY` | `element/shell/ASDShellT3.h` |
| `Actuator` | REAL | **Ne** | `NONE` | `element/adapter/Actuator.h` |
| `ActuatorCorot` | REAL | **Ne** | `NONE` | `element/adapter/ActuatorCorot.h` |
| `Adapter` | REAL | **Ne** | `NONE` | `element/adapter/Adapter.h` |
| `AxEqDispBeamColumn2d` | REAL | **Ne** | `FULL_DDM` | `element/dispBeamColumn/AxEqDispBeamColumn2d.h` |
| `BBarBrickUP` | REAL | Da | `PARAM_ONLY` | `element/UP-ucsd/BBarBrickUP.h` |
| `BBarFourNodeQuadUP` | REAL | Da | `PARAM_ONLY` | `element/UP-ucsd/BBarFourNodeQuadUP.h` |
| `BbarBrick` | REAL | Da | `PARAM_ONLY` | `element/brick/BbarBrick.h` |
| `BbarBrickWithSensitivity` | REAL | **Ne** | `FULL_DDM` | `element/brick/BbarBrickWithSensitivity.h` |
| `BeamContact2D` | REAL | Da | `PARAM_ONLY` | `element/UWelements/BeamContact2D.h` |
| `BeamContact2Dp` | REAL | Da | `PARAM_ONLY` | `element/UWelements/BeamContact2Dp.h` |
| `BeamContact3D` | REAL | Da | `PARAM_ONLY` | `element/UWelements/BeamContact3D.h` |
| `BeamContact3Dp` | REAL | Da | `PARAM_ONLY` | `element/UWelements/BeamContact3Dp.h` |
| `BeamEndContact3D` | REAL | Da | `NONE` | `element/UWelements/BeamEndContact3D.h` |
| `BeamEndContact3Dp` | REAL | Da | `NONE` | `element/UWelements/BeamEndContact3Dp.h` |
| `BeamGT` | REAL | **Ne** | `NONE` | `element/masonry/BeamGT.h` |
| `Brick` | REAL | Da | `PARAM_ONLY` | `element/brick/Brick.h` |
| `Brick8FiberOverlay` | REAL | Da | `NONE` | `element/UWelements/Brick8FiberOverlay.h` |
| `BrickUP` | REAL | Da | `PARAM_ONLY` | `element/UP-ucsd/BrickUP.h` |
| `ComponentElement2d` | REAL | Da | `PARAM_ONLY` | `element/componentElement/ComponentElement2d.h` |
| `ComponentElement3d` | REAL | Da | `PARAM_ONLY` | `element/componentElement/ComponentElement3d.h` |
| `ConstantPressureVolumeQuad` | REAL | Da | `NONE` | `element/fourNodeQuad/ConstantPressureVolumeQuad.h` |
| `CorotTruss` | REAL | Da | `PARAM_ONLY` | `element/truss/CorotTruss.h` |
| `CorotTruss2` | REAL | **Ne** | `NONE` | `element/truss/CorotTruss2.h` |
| `CorotTrussSection` | REAL | Da | `NONE` | `element/truss/CorotTrussSection.h` |
| `CoupledZeroLength` | REAL | Da | `FULL_DDM` | `element/zeroLength/CoupledZeroLength.h` |
| `DispBeamColumn2d` | REAL | Da | `FULL_DDM` | `element/dispBeamColumn/DispBeamColumn2d.h` |
| `DispBeamColumn2dInt` | REAL | **Ne** | `NONE` | `element/dispBeamColumnInt/DispBeamColumn2dInt.h` |
| `DispBeamColumn2dThermal` | REAL | Da | `FULL_DDM` | `element/dispBeamColumn/DispBeamColumn2dThermal.h` |
| `DispBeamColumn2dWithSensitivity` | REAL | **Ne** | `FULL_DDM` | `element/dispBeamColumn/DispBeamColumn2dWithSensitivity.h` |
| `DispBeamColumn3d` | REAL | Da | `FULL_DDM` | `element/dispBeamColumn/DispBeamColumn3d.h` |
| `DispBeamColumn3dID` | REAL | **Ne** | `FULL_DDM` | `element/dispBeamColumn/DispBeamColumn3dID.h` |
| `DispBeamColumn3dThermal` | REAL | Da | `FULL_DDM` | `element/dispBeamColumn/DispBeamColumn3dThermal.h` |
| `DispBeamColumn3dWithSensitivity` | REAL | **Ne** | `FULL_DDM` | `element/dispBeamColumn/DispBeamColumn3dWithSensitivity.h` |
| `DispBeamColumnAsym3d` | REAL | Da | `FULL_DDM` | `element/dispBeamColumn/DispBeamColumnAsym3d.h` |
| `DispBeamColumnNL2d` | REAL | Da | `FULL_DDM` | `element/dispBeamColumn/DispBeamColumnNL2d.h` |
| `DispBeamColumnNL3d` | REAL | Da | `FULL_DDM` | `element/dispBeamColumn/DispBeamColumnNL3d.h` |
| `DispBeamColumnWarping3d` | REAL | **Ne** | `FULL_DDM` | `element/dispBeamColumn/DispBeamColumnWarping3d.h` |
| `E_SFI` | REAL | Da | `NONE` | `element/mvlem/E_SFI.h` |
| `E_SFI_MVLEM_3D` | REAL | Da | `NONE` | `element/mvlem/E_SFI_MVLEM_3D.h` |
| `EightNodeQuad` | REAL | Da | `PARAM_ONLY` | `element/fourNodeQuad/EightNodeQuad.h` |
| `ElasticBeam2d` | REAL | Da | `FULL_DDM` | `element/elasticBeamColumn/ElasticBeam2d.h` |
| `ElasticBeam3d` | REAL | Da | `FULL_DDM` | `element/elasticBeamColumn/ElasticBeam3d.h` |
| `ElasticBeamWarping3d` | REAL | **Ne** | `NONE` | `element/elasticBeamColumn/ElasticBeamWarping3d.h` |
| `ElasticTimoshenkoBeam2d` | REAL | Da | `PARAM_ONLY` | `element/elasticBeamColumn/ElasticTimoshenkoBeam2d.h` |
| `ElasticTimoshenkoBeam3d` | REAL | Da | `PARAM_ONLY` | `element/elasticBeamColumn/ElasticTimoshenkoBeam3d.h` |
| `ElasticTubularJoint` | REAL | **Ne** | `NONE` | `element/joint/ElasticTubularJoint.h` |
| `ElastomericBearingBoucWen2d` | REAL | Da | `NONE` | `element/elastomericBearing/ElastomericBearingBoucWen2d.h` |
| `ElastomericBearingBoucWen3d` | REAL | Da | `NONE` | `element/elastomericBearing/ElastomericBearingBoucWen3d.h` |
| `ElastomericBearingBoucWenMod3d` | REAL | **Ne** | `NONE` | `element/elastomericBearing/ElastomericBearingBoucWenMod3d.h` |
| `ElastomericBearingPlasticity2d` | REAL | Da | `NONE` | `element/elastomericBearing/ElastomericBearingPlasticity2d.h` |
| `ElastomericBearingPlasticity3d` | REAL | Da | `NONE` | `element/elastomericBearing/ElastomericBearingPlasticity3d.h` |
| `ElastomericBearingUFRP2d` | REAL | Da | `NONE` | `element/elastomericBearing/ElastomericBearingUFRP2d.h` |
| `ElastomericX` | REAL | Da | `NONE` | `element/elastomericBearing/ElastomericX.h` |
| `EmbeddedBeamInterfaceL` | REAL | Da | `NONE` | `element/UWelements/EmbeddedBeamInterfaceL.h` |
| `EnhancedQuad` | REAL | Da | `PARAM_ONLY` | `element/fourNodeQuad/EnhancedQuad.h` |
| `FPBearingPTV` | REAL | Da | `PARAM_ONLY` | `element/frictionBearing/FPBearingPTV.h` |
| `FSIFluidBoundaryElement2D` | REAL | Da | `NONE` | `element/absorbentBoundaries/FSIFluidBoundaryElement2D.h` |
| `FSIFluidElement2D` | REAL | Da | `NONE` | `element/absorbentBoundaries/FSIFluidElement2D.h` |
| `FSIInterfaceElement2D` | REAL | Da | `NONE` | `element/absorbentBoundaries/FSIInterfaceElement2D.h` |
| `FlatSliderSimple2d` | REAL | Da | `NONE` | `element/frictionBearing/FlatSliderSimple2d.h` |
| `FlatSliderSimple3d` | REAL | Da | `NONE` | `element/frictionBearing/FlatSliderSimple3d.h` |
| `ForceBeamColumn2d` | REAL | Da | `FULL_DDM` | `element/forceBeamColumn/ForceBeamColumn2d.h` |
| `ForceBeamColumn2dThermal` | REAL | **Ne** | `FULL_DDM` | `element/forceBeamColumn/ForceBeamColumn2dThermal.h` |
| `ForceBeamColumn3d` | REAL | Da | `FULL_DDM` | `element/forceBeamColumn/ForceBeamColumn3d.h` |
| `ForceBeamColumn3dThermal` | REAL | **Ne** | `FULL_DDM` | `element/forceBeamColumn/ForceBeamColumn3dThermal.h` |
| `ForceBeamColumnCBDI2d` | REAL | **Ne** | `FULL_DDM` | `element/forceBeamColumn/ForceBeamColumnCBDI2d.h` |
| `ForceBeamColumnCBDI3d` | REAL | **Ne** | `FULL_DDM` | `element/forceBeamColumn/ForceBeamColumnCBDI3d.h` |
| `ForceBeamColumnWarping2d` | REAL | **Ne** | `FULL_DDM` | `element/forceBeamColumn/ForceBeamColumnWarping2d.h` |
| `FourNodeQuad` | REAL | Da | `PARAM_ONLY` | `element/fourNodeQuad/FourNodeQuad.h` |
| `FourNodeQuad3d` | REAL | Da | `PARAM_ONLY` | `element/fourNodeQuad/FourNodeQuad3d.h` |
| `FourNodeQuadUP` | REAL | Da | `PARAM_ONLY` | `element/UP-ucsd/FourNodeQuadUP.h` |
| `FourNodeQuadWithSensitivity` | REAL | **Ne** | `FULL_DDM` | `element/fourNodeQuad/FourNodeQuadWithSensitivity.h` |
| `FourNodeTetrahedron` | REAL | Da | `PARAM_ONLY` | `element/tetrahedron/FourNodeTetrahedron.h` |
| `GenericClient` | REAL | **Ne** | `NONE` | `element/generic/GenericClient.h` |
| `GenericCopy` | REAL | **Ne** | `NONE` | `element/generic/GenericCopy.h` |
| `GradientInelasticBeamColumn2d` | REAL | Da | `NONE` | `element/gradientInelasticBeamColumn/GradientInelasticBeamColumn2d.h` |
| `GradientInelasticBeamColumn3d` | REAL | Da | `NONE` | `element/gradientInelasticBeamColumn/GradientInelasticBeamColumn3d.h` |
| `HDR` | REAL | Da | `NONE` | `element/elastomericBearing/HDR.h` |
| `Inerter` | REAL | Da | `NONE` | `element/twoNodeLink/Inerter.h` |
| `InertiaTruss` | REAL | Da | `DDM_PARTIAL` | `element/truss/InertiaTruss.h` |
| `Inno3DPnPJoint` | REAL | Da | `NONE` | `element/joint/Inno3DPnPJoint.h` |
| `Joint2D` | REAL | Da | `FULL_DDM` | `element/joint/Joint2D.h` |
| `LeadRubberX` | REAL | Da | `NONE` | `element/elastomericBearing/LeadRubberX.h` |
| `LehighJoint2d` | REAL | **Ne** | `NONE` | `element/joint/LehighJoint2d.h` |
| `LinearElasticSpring` | REAL | Da | `NONE` | `element/twoNodeLink/LinearElasticSpring.h` |
| `LysmerTriangle` | REAL | **Ne** | `PARAM_ONLY` | `element/absorbentBoundaries/LysmerTriangle.h` |
| `MEFI` | REAL | Da | `NONE` | `element/mefi/MEFI.h` |
| `MEFI_3D` | REAL | Da | `NONE` | `element/mefi/MEFI_3D.h` |
| `MVLEM` | REAL | Da | `NONE` | `element/mvlem/MVLEM.h` |
| `MVLEM_3D` | REAL | Da | `NONE` | `element/mvlem/MVLEM_3D.h` |
| `MasonPan12` | REAL | **Ne** | `NONE` | `element/masonry/MasonPan12.h` |
| `MasonPan3D` | REAL | **Ne** | `NONE` | `element/masonry/MasonPan3D.h` |
| `MixedBeamColumn2d` | REAL | Da | `NONE` | `element/mixedBeamColumn/MixedBeamColumn2d.h` |
| `MixedBeamColumn3d` | REAL | Da | `NONE` | `element/mixedBeamColumn/MixedBeamColumn3d.h` |
| `ModElasticBeam2d` | REAL | Da | `PARAM_ONLY` | `element/elasticBeamColumn/ModElasticBeam2d.h` |
| `ModElasticBeam3d` | REAL | Da | `PARAM_ONLY` | `element/elasticBeamColumn/ModElasticBeam3d.h` |
| `N4BiaxialTruss` | REAL | **Ne** | `NONE` | `element/truss/N4BiaxialTruss.h` |
| `NineFourNodeQuadUP` | REAL | Da | `PARAM_ONLY` | `element/UP-ucsd/Nine_Four_Node_QuadUP.h` |
| `NineNodeMixedQuad` | REAL | Da | `NONE` | `element/fourNodeQuad/NineNodeMixedQuad.h` |
| `NineNodeQuad` | REAL | Da | `PARAM_ONLY` | `element/fourNodeQuad/NineNodeQuad.h` |
| `PFEMElement2DFIC` | REAL | **Ne** | `NONE` | `element/PFEMElement/PFEMElement2DFIC.h` |
| `PML2D` | REAL | Da | `NONE` | `element/PML/PML2D.h` |
| `PML2DVISCOUS` | REAL | Da | `NONE` | `element/PML/PML2DVISCOUS.h` |
| `PML2D_12` | REAL | Da | `NONE` | `element/PML/PML2D_12.h` |
| `PML2D_3` | REAL | Da | `NONE` | `element/PML/PML2D_3.h` |
| `PML2D_5` | REAL | Da | `NONE` | `element/PML/PML2D_5.h` |
| `PML3D` | REAL | Da | `NONE` | `element/PML/PML3D.h` |
| `PileToe3D` | REAL | **Ne** | `NONE` | `element/UWelements/PileToe3D.h` |
| `Quad4FiberOverlay` | REAL | Da | `NONE` | `element/UWelements/Quad4FiberOverlay.h` |
| `RJWatsonEQS2d` | REAL | Da | `NONE` | `element/frictionBearing/RJWatsonEQS2d.h` |
| `RJWatsonEQS3d` | REAL | Da | `NONE` | `element/frictionBearing/RJWatsonEQS3d.h` |
| `SFI_MVLEM` | REAL | Da | `NONE` | `element/mvlem/SFI_MVLEM.h` |
| `SFI_MVLEM_3D` | REAL | Da | `NONE` | `element/mvlem/SFI_MVLEM_3D.h` |
| `SSPbrick` | REAL | Da | `PARAM_ONLY` | `element/UWelements/SSPbrick.h` |
| `SSPbrickUP` | REAL | Da | `PARAM_ONLY` | `element/UWelements/SSPbrickUP.h` |
| `SSPquad` | REAL | Da | `PARAM_ONLY` | `element/UWelements/SSPquad.h` |
| `SSPquadUP` | REAL | Da | `PARAM_ONLY` | `element/UWelements/SSPquadUP.h` |
| `ShellDKGQ` | REAL | Da | `PARAM_ONLY` | `element/shell/ShellDKGQ.h` |
| `ShellDKGT` | REAL | Da | `PARAM_ONLY` | `element/shell/ShellDKGT.h` |
| `ShellMITC4` | REAL | Da | `PARAM_ONLY` | `element/shell/ShellMITC4.h` |
| `ShellMITC4Thermal` | REAL | **Ne** | `NONE` | `element/shell/ShellMITC4Thermal.h` |
| `ShellMITC9` | REAL | Da | `PARAM_ONLY` | `element/shell/ShellMITC9.h` |
| `ShellNLDKGQ` | REAL | Da | `PARAM_ONLY` | `element/shell/ShellNLDKGQ.h` |
| `ShellNLDKGQThermal` | REAL | **Ne** | `NONE` | `element/shell/ShellNLDKGQThermal.h` |
| `ShellNLDKGT` | REAL | Da | `PARAM_ONLY` | `element/shell/ShellNLDKGT.h` |
| `ShellNLDKGTThermal` | REAL | **Ne** | `PARAM_ONLY` | `element/shell/ShellNLDKGTThermal.h` |
| `SimpleContact2D` | REAL | **Ne** | `PARAM_ONLY` | `element/UWelements/SimpleContact2D.h` |
| `SimpleContact3D` | REAL | **Ne** | `PARAM_ONLY` | `element/UWelements/SimpleContact3D.h` |
| `SingleFPSimple2d` | REAL | Da | `PARAM_ONLY` | `element/frictionBearing/SingleFPSimple2d.h` |
| `SingleFPSimple3d` | REAL | Da | `PARAM_ONLY` | `element/frictionBearing/SingleFPSimple3d.h` |
| `SixNodeTri` | REAL | Da | `PARAM_ONLY` | `element/fourNodeQuad/SixNodeTri.h` |
| `SurfaceLoad` | REAL | Da | `NONE` | `element/surfaceLoad/SurfaceLoad.h` |
| `TenNodeTetrahedron` | REAL | Da | `PARAM_ONLY` | `element/tetrahedron/TenNodeTetrahedron.h` |
| `TimoshenkoBeamColumn2d` | REAL | Da | `FULL_DDM` | `element/dispBeamColumn/TimoshenkoBeamColumn2d.h` |
| `TimoshenkoBeamColumn3d` | REAL | Da | `FULL_DDM` | `element/dispBeamColumn/TimoshenkoBeamColumn3d.h` |
| `Tri31` | REAL | Da | `PARAM_ONLY` | `element/triangle/Tri31.h` |
| `TriSurfaceLoad` | REAL | Da | `NONE` | `element/surfaceLoad/TriSurfaceLoad.h` |
| `TripleFrictionPendulum` | REAL | Da | `NONE` | `element/frictionBearing/TripleFrictionPendulum.h` |
| `TripleFrictionPendulumX` | REAL | Da | `NONE` | `element/frictionBearing/TripleFrictionPendulumX.h` |
| `Truss` | REAL | Da | `FULL_DDM` | `element/truss/Truss.h` |
| `Truss2` | REAL | Da | `FULL_DDM` | `element/truss/Truss2.h` |
| `TrussSection` | REAL | Da | `FULL_DDM` | `element/truss/TrussSection.h` |
| `TwentyEightNodeBrickUP` | REAL | Da | `PARAM_ONLY` | `element/UP-ucsd/Twenty_Eight_Node_BrickUP.h` |
| `Twenty_Node_Brick` | REAL | **Ne** | `NONE` | `element/brick/Twenty_Node_Brick.h` |
| `TwoNodeLink` | REAL | Da | `PARAM_ONLY` | `element/twoNodeLink/TwoNodeLink.h` |
| `TwoNodeLinkSection` | REAL | Da | `PARAM_ONLY` | `element/twoNodeLink/TwoNodeLinkSection.h` |
| `ZeroLength` | REAL | Da | `FULL_DDM` | `element/zeroLength/ZeroLength.h` |
| `ZeroLengthContact2D` | REAL | Da | `NONE` | `element/zeroLength/ZeroLengthContact2D.h` |
| `ZeroLengthContact3D` | REAL | Da | `NONE` | `element/zeroLength/ZeroLengthContact3D.h` |
| `ZeroLengthContactASDimplex` | REAL | Da | `PARAM_ONLY` | `element/zeroLength/ZeroLengthContactASDimplex.h` |
| `ZeroLengthND` | REAL | Da | `NONE` | `element/zeroLength/ZeroLengthND.h` |
| `ZeroLengthRocking` | REAL | **Ne** | `PARAM_ONLY` | `element/zeroLength/ZeroLengthRocking.h` |
| `ZeroLengthSection` | REAL | Da | `FULL_DDM` | `element/zeroLength/ZeroLengthSection.h` |
| `ZeroLengthVG_HG` | REAL | **Ne** | `FULL_DDM` | `element/zeroLength/ZeroLengthVG_HG.h` |
| `beam2d02` | REAL | **Ne** | `NONE` | `element/beam2d/beam2d02.h` |
| `beam2d03` | REAL | **Ne** | `NONE` | `element/beam2d/beam2d03.h` |
| `beam2d04` | REAL | **Ne** | `NONE` | `element/beam2d/beam2d04.h` |
| `beam3d01` | REAL | **Ne** | `NONE` | `element/beam3d/beam3d01.h` |
| `beam3d02` | REAL | **Ne** | `NONE` | `element/beam3d/beam3d02.h` |
| `fElement` | REAL | **Ne** | `NONE` | `element/feap/fElement.h` |
| `fElmt02` | REAL | **Ne** | `NONE` | `element/feap/fElmt02.h` |
| `fElmt05` | Naslijeđeno (fElement) | **Ne** | `NONE` | `element/feap/fElmt05.h` |

### 8.5. CrdTransf (9 klasa)

| Klasa | `sendSelf`/`recvSelf` | Broker | Sensitivity | Zaglavlje (`.h`) |
| :--- | :---: | :---: | :---: | :--- |
| `Corot3DBattini` | REAL | **Ne** | `NONE` | `coordTransformation/Corot3DBattini.h` |
| `CorotCrdTransf2d` | REAL | Da | `FULL_DDM` | `coordTransformation/CorotCrdTransf2d.h` |
| `CorotCrdTransf3d` | REAL | Da | `NONE` | `coordTransformation/CorotCrdTransf3d.h` |
| `CorotCrdTransfWarping2d` | REAL | **Ne** | `FULL_DDM` | `coordTransformation/CorotCrdTransfWarping2d.h` |
| `CorotCrdTransfWarping3d` | REAL | **Ne** | `NONE` | `coordTransformation/CorotCrdTransfWarping3d.h` |
| `LinearCrdTransf2d` | REAL | Da | `FULL_DDM` | `coordTransformation/LinearCrdTransf2d.h` |
| `LinearCrdTransf3d` | REAL | Da | `DDM_PARTIAL` | `coordTransformation/LinearCrdTransf3d.h` |
| `PDeltaCrdTransf2d` | REAL | Da | `NONE` | `coordTransformation/PDeltaCrdTransf2d.h` |
| `PDeltaCrdTransf3d` | REAL | Da | `NONE` | `coordTransformation/PDeltaCrdTransf3d.h` |

### 8.6. BeamIntegration (21 klasa)

| Klasa | `sendSelf`/`recvSelf` | Broker | Sensitivity | Zaglavlje (`.h`) |
| :--- | :---: | :---: | :---: | :--- |
| `ChebyshevBeamIntegration` | STATELESS_OK | Da | `NONE` | `element/forceBeamColumn/ChebyshevBeamIntegration.h` |
| `CompositeSimpsonBeamIntegration` | STATELESS_OK | Da | `NONE` | `element/forceBeamColumn/CompositeSimpsonBeamIntegration.h` |
| `ConcentratedCurvatureBeamIntegration` | REAL | Da | `FULL_DDM` | `element/forceBeamColumn/ConcentratedCurvatureBeamIntegration.h` |
| `ConcentratedPlasticityBeamIntegration` | REAL | Da | `DDM_PARTIAL` | `element/forceBeamColumn/ConcentratedPlasticityBeamIntegration.h` |
| `DistHingeIntegration` | REAL | Da | `FULL_DDM` | `element/forceBeamColumn/DistHingeIntegration.h` |
| `FixedLocationBeamIntegration` | REAL | Da | `DDM_PARTIAL` | `element/forceBeamColumn/FixedLocationBeamIntegration.h` |
| `HingeEndpointBeamIntegration` | REAL | Da | `FULL_DDM` | `element/forceBeamColumn/HingeEndpointBeamIntegration.h` |
| `HingeMidpointBeamIntegration` | REAL | Da | `FULL_DDM` | `element/forceBeamColumn/HingeMidpointBeamIntegration.h` |
| `HingeRadauBeamIntegration` | REAL | Da | `FULL_DDM` | `element/forceBeamColumn/HingeRadauBeamIntegration.h` |
| `HingeRadauTwoBeamIntegration` | REAL | Da | `FULL_DDM` | `element/forceBeamColumn/HingeRadauTwoBeamIntegration.h` |
| `LegendreBeamIntegration` | STATELESS_OK | Da | `NONE` | `element/forceBeamColumn/LegendreBeamIntegration.h` |
| `LobattoBeamIntegration` | STATELESS_OK | Da | `NONE` | `element/forceBeamColumn/LobattoBeamIntegration.h` |
| `LowOrderBeamIntegration` | REAL | Da | `FULL_DDM` | `element/forceBeamColumn/LowOrderBeamIntegration.h` |
| `MidDistanceBeamIntegration` | REAL | Da | `DDM_PARTIAL` | `element/forceBeamColumn/MidDistanceBeamIntegration.h` |
| `NewtonCotesBeamIntegration` | STATELESS_OK | Da | `NONE` | `element/forceBeamColumn/NewtonCotesBeamIntegration.h` |
| `RadauBeamIntegration` | STATELESS_OK | Da | `NONE` | `element/forceBeamColumn/RadauBeamIntegration.h` |
| `RegularizedHingeIntegration` | REAL | Da | `FULL_DDM` | `element/forceBeamColumn/RegularizedHingeIntegration.h` |
| `SimpsonBeamIntegration` | STATELESS_OK | Da | `NONE` | `element/forceBeamColumn/SimpsonBeamIntegration.h` |
| `TrapezoidalBeamIntegration` | STATELESS_OK | Da | `NONE` | `element/forceBeamColumn/TrapezoidalBeamIntegration.h` |
| `UserDefinedBeamIntegration` | REAL | Da | `PARAM_ONLY` | `element/forceBeamColumn/UserDefinedBeamIntegration.h` |
| `UserDefinedHingeIntegration` | REAL | Da | `NONE` | `element/forceBeamColumn/UserDefinedHingeIntegration.h` |

### 8.7. Damping (4 klasa)

| Klasa | `sendSelf`/`recvSelf` | Broker | Sensitivity | Zaglavlje (`.h`) |
| :--- | :---: | :---: | :---: | :--- |
| `SecStifDamping` | REAL | Da | `PARAM_ONLY` | `damping/SecStifDamping.h` |
| `URDDamping` | REAL | Da | `NONE` | `damping/URDDamping.h` |
| `URDDampingbeta` | REAL | Da | `NONE` | `damping/URDDampingbeta.h` |
| `UniformDamping` | REAL | Da | `PARAM_ONLY` | `damping/UniformDamping.h` |

