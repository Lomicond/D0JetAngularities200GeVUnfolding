# Efektivní poloměry v run_final.py

## Instalace a spuštění

Balíček rozbal mimo hlavní projekt. V adresáři projektu (s config.h a run_final.py) spusť:

```bash
python3 /cesta/k/effective_radius_update/install_effective_radii.py
```

Instalátor přidá pouze nové hooky do tvého run_final.py; ostatní lokální opravy zachová.
Před změnou vytvoří zálohy. Pokud nesedí očekávaná struktura skriptu, odmítne jej změnit.
Do `Systematics/` přidá `run_effective_radii.py` a `effective_radii_config.json`.
Nic v již vytvořených FinalRuns ručně nepřepisuj.

Potom normálně pokračuj:

```bash
python3 run_final.py --resume FinalRuns/20261206_091134_2vo6ms_v --both
```

Nový krok `effective_radii` se spustí v obou intervalech po kombinaci systematik,
před finálními grafy. Při shodných podpisech staré kroky pouze ověří a přeskočí.
Nové výsledky patří do `Systematics/EffectiveRadius_1_10` nebo `_5_10` uvnitř daného běhu.
Příznak `--no-plots` potlačuje původní finální grafy, nikoli výpočet a diagnostiku poloměrů.

**Jen dopočet z hotového běhu, bez průchodu předchozími kroky:**

```bash
python3 Systematics/run_effective_radii.py \
  --run FinalRuns/20261206_091134_2vo6ms_v
python3 Systematics/run_effective_radii.py \
  --run FinalRuns/20261206_091134_2vo6ms_v_D0Pt_5_10
```

Volba reprezentanta binu:

```bash
python3 Systematics/run_effective_radii.py \
  --run FinalRuns/20261206_091134_2vo6ms_v --centroid exponential
# nebo plná pipeline:
python3 run_final.py --resume FinalRuns/20261206_091134_2vo6ms_v --both --centroid linear
```

Možnosti: `center` (výchozí), `linear`, `exponential`. Vždy se uloží všechny tři metody;
přepínač určuje hlavní tabulky a zvýrazněný výsledek v PDF. Změna metody nevyžaduje nový
sPlot, cache ani unfolding. Existující MC korelace se načtou, pokud odpovídají vstupům.
Samostatný skript používá konfiguraci vedle sebe; uloženou konfiguraci běhu lze zvolit přes
`--config FinalRuns/BEH/Systematics/effective_radii_config.json`.

Závislosti: `numpy`, `uproot`, `matplotlib`; využívá také existující kopii finálního
combineru v `Combined_*/tools/`. Není potřeba RooUnfold pro tento dopočet.
Pokud chybí: `python3 -m pip install numpy uproot matplotlib` do stejného Pythonu jako pipeline.

## Co se počítá

- Všechny regularní biny, **včetně posledního**, bez under/overflow.
- Diferenciální spektra se násobí šířkou binu. Záporné obsahy se zde znovu nenulují.
- Úzký bodový bin u nuly má reprezentanta přesně 0, u lambda_0^1 přesně 1.
  Jeho yield i kovariance zůstávají ve výpočtu. Nezapojuje se do odhadu okolních směrnic.
- Střední hodnoty z `Lambda{index}_{cent}_it3_ICS`; index it3 je čtvrtá iterace.
  Statistická chyba používá odpovídající plnou matici `CovStat_...`.
- Poloměr `Rjet * (mean_alpha / mean_beta) ** (1 / (alpha - beta))`.
  Rjet=0.4. Všech 15 dvojic alpha>beta z {0,0.5,1,1.5,2,3}.
  `include_alpha_zero: false` omezí výpočet na 10 dvojic pěti původních angularit.
  Tyto dvojice nejsou nezávislá měření; skript z nich nedělá vážený průměr.
- Hodnota nad Rjet se uměle neořezává.

### Centroidy a jejich statistická chyba

Lokální algoritmus odpovídá dřívějšímu `LocalAngularityCentroids.C`, nikoli globálnímu
fitování generalizované gamma distribuce v přiloženém `FitAngularityCentroids(1).C`.
Směrnice uvnitř rozsahu: minmod levé a pravé sečny; krajní bin: jednostranná sečna.
Lineární aproximace používá hustoty a omezuje směrnici pro nezápornou lokální funkci.
Exponenciální aproximace používá logaritmy průměrných hustot. Každý bin zachovává svůj yield.
Nekladný bin nebo nekladný potřebný soused => návrat ke středu, explicitně označený v tabulce.
Log-sečna mezi různě širokými biny je lokální aproximace, nikoli přesný fit binových integrálů.

Pro středy je gradient přesně `width_i * (x_i - mean) / yield`.
Pro centroidy výchozí `centroid_error: total_jacobian` numericky derivuje celý odhad
včetně závislosti centroidů na hustotách; poté počítá `gradient^T CovStat gradient`.
To je lokální lineární propagace. Minmod, omezení směrnic a přechody přes nulovou hustotu
nejsou hladké, proto to nenahrazuje kompletní společné toy-MC ověření.
`centroid_error: fixed` použije podmíněnou chybu při fixovaných centroidech.
Podmíněná chyba je pro srovnání vždy v `centroid_comparison.tsv`.
Rozdíl tří metod se zatím **nepřidává automaticky do systematiky**.

### Korelace z MC

Vstup se přečte z `McJetsFileData` uloženého `config.h`, případně `--mc SOUBOR`.
True-level strom `jets`, větve `mcJetLambda1_0`, `_0_5`, `_1`, `_1_5`, `_2`, `_3`.
Výběr: 5<=mcJetPt<20, |mcJetEta|<0.6, daný interval mcD0Pt a |mcD0Rapidity|<0.6.
Oproti přiloženému původnímu skriptu je přidán explicitní cut rapidity.
Názvy/výběry jsou v JSON konfiguraci; chybějící povinná větev je chyba, nepřeskakuje se.

Stejně jako původní korelační skript používá výchozí režim **nevážený MC a pooling
centralit**. Nejde o nové automatické použití všech vah z Machine.C!
Stejná korelační matice je použita pro tři centrálnosti, samostatně pro oba D0 intervaly.
`mc_weight_branch` umožňuje explicitní nezápornou váhu existující ve stromu.
Pokud je zapnutá, korelace průměrů se odhaduje z vlivových funkcí s w^2:
`sum w^2 (x-mean)(x-mean)^T / (sum w)^2`, ne obecně z `Cov_jet / Neff`.
Nejde o přepočet FONLL/gRefMult funkcí z Machine.C; pokud je chceš i zde, musí se doplnit
stejný konkrétní váhovací předpis nebo dodat připravená větev.

Přenos MC rho do statistické chyby poměru unfolded průměrů je **aproximace**.
Rovnost rho(průměry)=rho(jety) je přesná pro společný nevážený iid vzorek, nikoli obecně
pro dva zvlášť unfolded odhady. Předpokládají se nezávislé řádky MC; více kandidátů ze
stejné události by vyžadovalo event-level zacházení. Nejistota samotného MC rho se nepřidává.
`stat_rho0` v `centroid_comparison.tsv` ukazuje chybu při ignorování této korelace.
Nulová MC variance některé angularity znamená nedefinovanou korelaci a běh se zastaví.

### Systematická chyba

Nestačí konečné chyby po jednotlivých binech: chybí informace o společném směru posunů.
Skript proto čte **původní spektra každé systematické varianty**, která pipeline uchovala.
Pro každou metodu znovu spočítá means i Reff, potom kombinuje jejich odchylky:

- sWeight, D0Meson, iterace, prior a JetsReco: obě angularity ze stejné varianty;
- jet-pT binning: stejný run_id pro čitatele a jmenovatele;
- binning druhé proměnné: kartézský součin dvou samostatných scanů,
  tedy explicitní předpoklad nezávislé volby binování obou angularit. Žádné párování
  náhodně shodných run_id. Nominál se do RMS nezařazuje.

Kombinační pravidla (RMS, envelope, max, součet skupin a Barlow pro JetsReco)
se převezmou z `Combined_*/combiner_config.json`. Barlow se vyhodnotí z chyb
**odvozeného pozorovatelného**, nikoli z již očištěných chyb jednotlivých binů.
Tato Barlow kontrola má stejné aproximace statistické kovariance jako vlastní Reff.
PriorShape/JetsReco se porovnávají s vlastními kontrolními nominály; relativní posun
se přiřadí společnému nominálu. Rozdíly kontrol jsou zvlášť v `control_comparison.tsv`.
Normalizační nejistoty BR, Ncoll se sem nepřidávají: ve středních hodnotách se vykrátí.
MC rho se **nepoužívá pro systematickou kovarianci**; tu zachovávají společné variace.

## Výstupy

- `angularity_means.tsv`, `effective_radii.tsv`: zvolená metoda, stat i rozpad sys,
  asymetrická/symetrizovaná celková systematika, 3 centrality;
- `all_results.tsv`: totéž pro všechny tři metody;
- `components_center/linear/exponential.tsv`: jednotlivé odchylky před kombinací;
- `barlow_details.tsv`, `control_comparison.tsv`: kontrolní tabulky;
- `centroids.tsv`: reprezentant, hustota a yield každého binu;
- `centroid_comparison.tsv`: hodnoty a statistické chyby různých metod, rho=0 kontrola;
- `mc_correlations.json`: matice, počty, efektivní statistika, selekce a vstup;
- `effective_radii.root`: adresáře center/linear/exponential, v nich TTrees mean/radius;
  dále TH2 mc_rho, CovStatMeans_cent* (MC-rho aproximace) a metadata. Pořadí os mc_rho je uvedeno v metadata.alphas;
- `effective_radii.pdf`: korelace, means a všechny dvojice Reff, chyby i srovnání centroidů;
- `metadata.json`, `COMPLETE.json`: nastavení, provenience a kontrola úplnosti.

Pokud JetsReco stále používá testovací stejné vstupy, zůstává celý výsledek označen TEST ONLY.

## Testy

```bash
python3 Tests/test_effective_radii.py
# Navíc malý test celého postprocessingu na umělých ROOT souborech:
python3 Tests/test_effective_radii.py Systematics/systematics_final_combiner_v10.py
```

Ověřeno: analytická kovariance středu, nulový/bodový bin, centroidy známé funkce,
Jacobian, invariance vůči normalizaci, rho=0/1 v propagaci poloměru, 189 výsledků
(3 metody × 3 centrality × (6 means + 15 poloměrů)), kartézské párování,
ROOT/TSV/PDF výstupy a správné nuly pro čistě normalizační systematiku.
Plná produkční ROOT data zde nebyla k dispozici; celý produkční běh nebyl spuštěn.
