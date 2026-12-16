# MC-ISTNs — Ολοκληρωμένα Δορυφορικά-Επίγεια Δίκτυα

Προσομοίωση σε MATLAB ενός δικτύου 5G NR (UMa) μαζί με δορυφόρους LEO, με
κινητικότητα κατά 3GPP (Event A3, RLF, MLB) και απόφαση handover με ML στον
σταθμό, που μειώνει τα ping-pong handovers.

## Σενάριο

| Στοιχείο | Τιμή | Πηγή |
|---|---|---|
| Επίγειο δίκτυο | 19 sites × 3 τομείς, ISD 500 m, 25 m, wrap-around | TR 38.901 Πίν. 7.2-1, 7.8-1 |
| Κανάλι επίγειο | UMa, χωρικά συνεπές LOS (soft), σκίαση, Rician/Rayleigh | TR 38.901 §7.4, §7.6.3.3 |
| Δορυφόροι | 3 × LEO-600, S-band, μάσκα 20°, FRF 1 | TR 38.821 Πίν. 6.1.1.1-1 |
| Κανάλι δορυφορικό | FSPL + αέρια + SF + CL, πιθανότητα LOS, Rician K (σενάριο Urban)· εναλλακτικά Shadowed Rician | TR 38.811 §6.6.1-6.6.4, §6.7.2· Abdi et al. 2003 |
| Χρήστες | 10–30 ανά διέλευση, 3 km/h, τυχαία κατεύθυνση | ITU-R M.2412-0 §8.4 |
| Βήμα | 0.2 s (περίοδος L1→L3) | TR 36.839 Πίν. 5.3.2.1, TS 38.133 |
| Μέτρηση | μέσος όρος 200 ms + φίλτρο L3 (K = 4) | TS 38.331 §5.5.3.2 |
| Handover | Event A3, Hys 3 dB, TTT 480 ms | TS 38.331 §5.5.4.4, TR 36.839 Set 1 |
| RLF | Qout −8 dB, Qin −6 dB, T310 1 s | TS 38.331 §5.3.10, TR 36.839 |
| Ping-pong | επιστροφή με παραμονή < MTS 1 s | TR 36.839 Ορισμός 5 |
| MLB | Ocn = 6 dB × διαφορά εικονικού φόρτου | TS 38.300 §15.5.1, Nasri & Altman, Awada et al. |
| Χωρητικότητα | Shannon με όριο MCS 28, ίσος διαμοιρασμός | TS 38.214 |
| Ενέργεια | EARTH (BS), γραμμικός ενισχυτής (δορυφόρος) | Auer et al. 2011 |
| Διάρκεια | 300 διελεύσεις × 900 s, 95% CI | ITU-R M.2412-0 §7.1 |

## Πολιτικές

Όλες τρέχουν στην ίδια πραγματοποίηση καναλιού, οπότε οι συγκρίσεις γίνονται
κατά ζεύγη ανά διέλευση.

| Πολιτική | Περιγραφή |
|---|---|
| `Actual` | επίγειοι και δορυφορικοί υποψήφιοι, A3 |
| `TerrestrialOnly` / `SatelliteOnly` | μόνο ένα σκέλος |
| `ActualMLB` / `TerrestrialOnlyMLB` | A3 με εξισορρόπηση φόρτου |
| `ActualML` / `ActualMLBML` | ίδιες με απόφαση ML: αναβολή του handover αν P(ping-pong) > κατώφλι |

Στα γραφήματα οι πολιτικές εμφανίζονται ως Hybrid, TN only, NTN only,
Hybrid + MLB, TN only + MLB, Hybrid + ML και Hybrid + MLB + ML.

## Απόφαση handover με ML

- **Είσοδοι.** Μόνο ό,τι ξέρει ο σταθμός τη στιγμή της αναφοράς A3
  (`handoverFeatures.m`): μετρήσεις L3 και τάσεις τους (Aggarwal et al.),
  ιστορικό παραμονής (TS 38.413), φόρτος (TS 38.423) και γεωμετρία.
- **Ετικέτα.** Ping-pong κατά TR 36.839 Ορισμός 5. Χρησιμοποιείται μόνο ως
  ετικέτα, ποτέ ως είσοδος.
- **Εκπαίδευση.** Random Forest σε ξεχωριστούς σπόρους (seed 1000), με CV ανά
  διέλευση· κατώφλι μέγιστου F1 στις out-of-fold προβλέψεις.
- **Απόφαση.** Μετά τον TTT, ο σταθμός ρωτά το μοντέλο πριν στείλει την εντολή.
  Αν P(ping-pong) > 0.069, το handover αναβάλλεται έως την επόμενη αναφορά
  (`reportInterval` 240 ms → 2 βήματα). Αν η συνθήκη A3 πάψει να ισχύει, το
  handover ακυρώνεται. Ο στόχος και οι παράμετροι του A3 δεν αλλάζουν.
- **Αξιολόγηση.** Σε κλειστό βρόχο (seed 42). Τα χαρακτηριστικά κάθε εντολής
  υπολογίζονται δύο φορές (απόφαση και καταγραφή) και συγκρίνονται bit προς bit.
- **Αποτελέσματα.** Συμπεράσματα και αριθμοί στο [THESIS_NOTES.md](THESIS_NOTES.md).

## Κύρια αποτελέσματα

300 διελεύσεις, διαφορές κατά ζεύγη με 95% CI.

| Σύγκριση | Αποτέλεσμα |
|---|---|
| Hybrid έναντι TN only | −71% RLF, +56.7% ενεργειακή απόδοση, −11.1% μέσος ρυθμός (43.5% των χρηστών στον δορυφόρο) |
| Hybrid + MLB έναντι Hybrid | +11.9% μέσος ρυθμός, στόχος υπηρεσίας 75.9% → 93.2%, αλλά +77% handovers και ×9.9 ping-pong |
| Hybrid + MLB + ML έναντι Hybrid + MLB | −33.2% ping-pong, −5.6% handovers, −3.6% RLF, ρυθμός και ενέργεια αμετάβλητα |
| Hybrid + ML έναντι Hybrid | σχεδόν καμία επέμβαση (0.001 αναβολές ανά χρήστη ανά λεπτό) |

## Εκτέλεση

Απαιτήσεις:

- MATLAB R2026a (ή νεότερο) με 5G, Mapping, Phased Array και Communications Toolbox.
- Parallel Computing Toolbox (προαιρετικό).
- Python 3 με `Model/requirements.txt`.

```matlab
addpath('PROD');
% 1) Δεδομένα εκπαίδευσης (χωρίς ML)
d = fullfile(pwd,'Dataset','ml_train','seed1000');
runSimulation(struct('rngSeed',1000,'numPasses',150,'mlGatePath','', ...
    'outputDir',d,'datasetPath',fullfile(d,'dataset.csv'), ...
    'handoverEventsPath',fullfile(d,'handover_events.mat'),'label','mltrain_seed1000'));
% 2) Εκπαίδευση (ρητά το seed 1000: έτσι εκπαιδεύτηκε το μοντέλο της v1)
system('python Model/train_handover_gate.py --events Dataset/ml_train/seed1000/handover_events.mat');
% 3) Αξιολόγηση όλων των πολιτικών
runSimulation();
% Επαληθεύσεις
linkBudgetValidation(); geometryValidation(); energyModelValidation();
% Μόνο τα γραφήματα, από τα αποθηκευμένα αποτελέσματα (χωρίς νέα εκτέλεση)
plotResults('Results/simulation_results.mat', 'Results');
```

```bash
# Μόνο τα γραφήματα του μοντέλου ML: επανεκπαίδευση στη μνήμη, έλεγχος ότι
# δίνει ακριβώς τις πιθανότητες του handover_gate.mat, χωρίς εγγραφή μοντέλου
python Model/train_handover_gate.py --plots-only
```

- **Διάρκεια** σε laptop με 6 workers: ~1.5 h για το βήμα 1, ~2 λεπτά για το
  βήμα 2, ~4 h για το βήμα 3.
- **Διακοπή.** Μια διακοπείσα εκτέλεση συνεχίζει από το σημείο ελέγχου.
- **Αναπαραγωγιμότητα.** Κάθε διέλευση έχει δικό της σπόρο
  (`rngSeed + passIdx`), οπότε η παράλληλη εκτέλεση δίνει τα ίδια αρχεία με
  τη σειριακή.
- **Μηνύματα.** Όλα τα μηνύματα της κονσόλας και τα γραφήματα είναι στα
  αγγλικά, με την ορολογία της 3GPP (TN/NTN, HO, RLF, A3, TTT, MLB).

## Γραφήματα

| Αρχείο | Περιεχόμενο |
|---|---|
| `policy_gain.png` | Υβριδικό δίκτυο έναντι TN only / NTN only: σχετική μεταβολή ρυθμού, ενέργειας, φασματικής απόδοσης, και μεταβολή σε ποσοστιαίες μονάδες |
| `mlb_gain.png` | MLB: κέρδος σε ρυθμό/ενέργεια και κόστος σε HO, RLF, ping-pong |
| `ml_gain.png` | Απόφαση handover με ML: μεταβολή κινητικότητας, ρυθμού, λόγων και handovers που αναβλήθηκαν |
| `handover_rates.png` | HO ανά τύπο, ping-pong, RLF και λόγος αποτυχίας HO ανά πολιτική |
| `convergence.png` | Σύγκλιση των 95% CI με το πλήθος διελεύσεων |
| `reference_pass.png` | Χρονοσειρές της διέλευσης αναφοράς: ανύψωση, χρήστες ανά στρώμα, SINR, ρυθμός |
| `network_snapshot.png` | Ουρανός (αζιμούθιο/ανύψωση) και κάτοψη δικτύου στη μέγιστη ανύψωση |
| `*_validation.png` | Επαληθεύσεις ισοζυγίου ζεύξης, γεωμετρίας, ενεργειακού μοντέλου |
| `Model/results_handover_gate/*.png` | Precision-recall, βαθμονόμηση, σημασία χαρακτηριστικών |

Τα συγκριτικά γραφήματα είναι forest plots της διαφοράς κατά ζεύγη ανά
διέλευση (μέση τιμή, 95% CI). Γεμάτο σημάδι: το CI δεν περιέχει το 0. Όπου η
βάση σύγκρισης είναι κοντά στο 0 (π.χ. ping-pong), δίνεται απόλυτη μεταβολή με
τον λόγο (×r) αντί για ποσοστό.

## Δομή

```
PROD/
  runSimulation.m          κύρια εκτέλεση: διελεύσεις, πολιτικές, στατιστική
  simulateScenario.m       ένα βήμα: κανάλι, SINR, A3/RLF/MLB/ML, κατανομή πόρων, ενέργεια
  handoverFeatures.m       χαρακτηριστικά της απόφασης handover (κοινά για εκπαίδευση και εφαρμογή)
  handoverGatePredict.m    πρόβλεψη του Random Forest μέσα στο MATLAB
  bsSectorGainDb.m         κέρδος κεραίας τομέα (TR 38.901 Πίν. 7.3-1)
  plotResults.m            όλα τα γραφήματα από το simulation_results.mat
  plotNetworkSnapshot.m    ουρανός και κάτοψη δικτύου στη μέγιστη ανύψωση
  thesisFigure.m, saveThesisFigure.m, thesisColors.m   κοινό ύφος γραφημάτων (Arial 9, 17 cm, 300 dpi)
  saveRunVersion.m         αρχειοθέτηση εκτέλεσης στο Results/runs/
  *Validation.m            επαληθεύσεις: ισοζύγιο ζεύξης, γεωμετρία, ενεργειακό μοντέλο
Model/
  train_handover_gate.py   εκπαίδευση του μοντέλου της απόφασης handover (Random Forest, κατώφλι, εξαγωγή σε .mat)
  results_handover_gate/   μοντέλο, metrics.json, γραφήματα
Results/                   γραφήματα και simulation_results.mat της τελικής εκτέλεσης
Results/runs/              παράμετροι και έξοδοι κάθε εκτέλεσης
Dataset/                   dataset.csv, handover_events.mat (παράγονται, εκτός git)
Thesis/latex/              κείμενο της διπλωματικής σε LaTeX (τοπικά, εκτός git)
```

## Διπλωματική (LaTeX)

Το κείμενο βρίσκεται στο `Thesis/latex/` (8 κεφάλαια και Παράρτημα Α με όλες τις
παραμέτρους και τις πηγές τους). Τα σχήματα του `Thesis/latex/figures/` είναι
αντίγραφα των PNG του `Results/` και του `Model/results_handover_gate/`.
Μεταγλώττιση με XeLaTeX και biber:

```bash
cd Thesis/latex
xelatex main && biber main && xelatex main && xelatex main
```
