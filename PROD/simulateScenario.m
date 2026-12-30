function [bestNodeVec, bestNodeTypeVec, bestDistanceVec, bestPathLossVec, ...
    bestSinrDbVec, capacityMbpsVec, bestElevationDegVec, ...
    nodePowerWattsVec, energyPerBitUJVec, ...
    bestBsSinrDbVec, bestBsDistanceVec, bestBsPathLossVec, ...
    satSlantRangeVec, satElevationVec, satPathLossVec, satSinrDbVec, ...
    newChannelState, networkEnergy, serviceStateVec, throughputMbpsVec, ...
    bsUnavailReasonVec, satUnavailReasonVec, policyKpis, newDecision] = ...
    simulateScenario(bs_geo, user_geo, sat_geo, wgs84, simParameters, satParameters, ...
                     prevChannelState, prevDecision)
% Ένα βήμα: SINR κάθε υποψηφίου, επιλογή MN και SN (A3, RLF· MR-DC, TS 37.340),
% χωρητικότητα και ενέργεια.
% prevChannelState/prevDecision: προηγούμενο βήμα (κενά στην αρχή).
if nargin < 7
    prevChannelState = [];
end
if nargin < 8
    prevDecision = [];
end

numUsers = size(user_geo,1);
numBs    = size(bs_geo,1);   % κελιά (TRxP): κόμβοι "BS1".."BSnumBs"
% Τομείς (TR 38.901 Πίν. 7.8-1)· χωρίς αυτούς, ένα κελί ανά σταθμό.
if isfield(simParameters, 'CellSite') && ~isempty(simParameters.CellSite)
    cellSite         = simParameters.CellSite(:);
    cellBoresightDeg = simParameters.CellBoresightDeg(:);
else
    cellSite         = (1:numBs)';
    cellBoresightDeg = [];
end
sectorized = ~isempty(cellBoresightDeg);
numSites   = max(cellSite);
siteGeo    = zeros(numSites, 3);
for k = 1:numSites
    siteGeo(k,:) = bs_geo(find(cellSite == k, 1), :);
end
numSats  = size(sat_geo,1);   % κόμβοι "SAT-k" (όλος ο αστερισμός)
% Ενεργοί: όσοι έχουν θέση (πάνω από τον ορίζοντα της περιοχής)· οι άλλοι NaN.
actSat   = find(all(isfinite(sat_geo), 2))';

% FRF (TR 38.821 Πίν. 6.1.1.1-5): δορυφόρος k στη ζώνη mod(k-1, FRF).
if isfield(satParameters, 'FreqReuse') && ~isempty(satParameters.FreqReuse)
    satFreqReuse = satParameters.FreqReuse;
else
    satFreqReuse = 1;
end
satSubBand = mod((0:numSats-1)', satFreqReuse);

%% ------------------ Bandwidth ------------------
BW_bs = simParameters.Carrier.NSizeGrid * 12 * ...
        simParameters.Carrier.SubcarrierSpacing * 1e3;   % Hz

%% ------------------ Noise power ------------------
kBoltz = physconst('Boltzmann');
NF = 10^(simParameters.RxNoiseFigure/10);
Teq = simParameters.RxAntTemperature + 290*(NF-1);
% kTB σε dBW
noisePowerBS_dBW  = 10*log10(kBoltz * Teq * BW_bs);
noisePowerSAT_dBW = 10*log10(kBoltz * Teq * satParameters.Bandwidth);

%% ------------------ Ελάχιστο χρησιμοποιήσιμο SINR ------------------
% SINR του MCS 0 (QPSK, R = 120/1024, TS 38.214 Πίν. 5.1.3.1-2)· κάτω από αυτό: εκτός κάλυψης.
minSpectralEfficiency = 0.2344;                        % bit/s/Hz (MCS 0)
minUsableSinrDb = 10*log10(2^minSpectralEfficiency - 1); % ≈ -7.53 dB

%% ------------------ Στόχος υπηρεσίας ------------------
% 5ο εκατοστημόριο SE χρήστη (ITU-R M.2410 / TR 37.910 Πίν. 5.4.1.1.1-1).
targetNormalizedSe = 0.3;   % bit/s/Hz

%% ------------------ Μοντέλο κίνησης ------------------
% FTP model 3 (TR 36.872 Πίν. A.1-1· TR 38.802 Πίν. A.2.1-1· TR 38.821 Πίν. 6.1.1.1-7):
% πακέτα 0.5 Mbytes (= 4 Mbit, TR 36.814 A.2.1.3.1), αφίξεις Poisson ρυθμού λ
% ανά χρήστη· ο χρόνος μετάδοσης μετράει από την άφιξη στην ουρά.
% Χωρίς simParameters.Traffic: full buffer.
traffic = struct('Model', "FullBuffer", 'PacketBits', 4e6, 'LambdaPerS', 0);
if isfield(simParameters, 'Traffic') && ~isempty(simParameters.Traffic)
    traffic = simParameters.Traffic;
end
isFtp = string(traffic.Model) == "FTP3";

%% ------------------ Ισχύς ανά αλυσίδα πομποδέκτη ------------------
% EARTH (Auer et al. 2011, εξ. 1, Πίν. 2): P_out ανά αλυσίδα, P_max = 20 W.
pOutTotalW    = 10^((simParameters.TxPower - 30)/10);
pOutPerChainW = pOutTotalW / simParameters.Power.NumTrx;
earthPmaxW    = 20;
if pOutPerChainW > earthPmaxW
    warning('simulateScenario:EarthOutOfRange', ...
        ['Power per transceiver chain %.1f W > P_max = %.0f W of the EARTH model ' ...
         '(Auer et al. 2011, Table 2). Increase simParameters.Power.NumTrx.'], ...
        pOutPerChainW, earthPmaxW);
end

%% ------------------ Διαλείψεις ------------------
terrKdBLos = 9;   % Rician K επίγειο LOS, TR 38.901 Πίν. 7.5-6
% Δορυφορικό κανάλι (satParameters.ChannelModel):
%   "38.811" (προεπιλογή): TR 38.811 V15.4.0 §6.6.1-6.6.2, §6.7.2, σενάριο
%            satParameters.NtnScenario ("DenseUrban", "Urban", "Suburban", "Rural").
%   "ShadowedRician": Abdi et al. 2003 (ανάλυση ευαισθησίας).
satChannelModel = "38.811";
if isfield(satParameters, 'ChannelModel') && ~isempty(satParameters.ChannelModel)
    satChannelModel = string(satParameters.ChannelModel);
end
switch satChannelModel
    case "38.811"
        ntnScenario = "Urban";
        if isfield(satParameters, 'NtnScenario') && ~isempty(satParameters.NtnScenario)
            ntnScenario = string(satParameters.NtnScenario);
        end
        ntnTab = ntnChannelTables38811(ntnScenario, satParameters.CarrierFrequency);
    case "ShadowedRician"
        satFadeElevRangeDeg = [20 80];   % πεδίο ισχύος της εξ. (19)
        satShadowDcorrM     = 37;        % TR 38.811 Πίν. 6.7.2-3a (SF, LOS)
    otherwise
        error('simulateScenario:SatChannelModel', ...
            'Unknown satParameters.ChannelModel "%s"; valid: "38.811", "ShadowedRician".', ...
            satChannelModel);
end

%% ------------------ A3: υστέρηση και χρόνος επιβεβαίωσης ------------------
% TS 38.331 §5.5.4.4 / §6.3.2. Χωρίς simParameters.Mobility: 0 dB, 0 ms.
if isfield(simParameters, 'Mobility')
    hysDb    = simParameters.Mobility.HysteresisDb;
    tttMs    = simParameters.Mobility.TimeToTriggerMs;
    dtSecHys = simParameters.Mobility.DtSeconds;
else
    hysDb = 0; tttMs = 0; dtSecHys = 1;
end
if isfield(simParameters, 'Mobility') && isfield(simParameters.Mobility, 'PingPongMtsS')
    pingPongMtsS = simParameters.Mobility.PingPongMtsS;
else
    pingPongMtsS = 1;
end
% Ping-pong: παραμονή < MTS (TR 36.839 Ορισμός 5), σε βήματα.
ppMaxStaySteps = max(1, ceil(pingPongMtsS/dtSecHys - 1e-9) - 1);
% TTT σε βήματα (προς τα πάνω).
nTtt = max(1, ceil(tttMs / (dtSecHys*1000)));

%% ------------------ Παρακολούθηση ζεύξης και RLF ------------------
% TS 38.331 §5.3.10, τιμές TR 36.839 Πίν. 5.2.1.3.1· μία ένδειξη ανά βήμα.
rlfP = struct('QoutDb', -8, 'QinDb', -6, 'T310Ms', 1000, 'N310', 1, 'N311', 1);
if isfield(simParameters, 'Mobility') && isfield(simParameters.Mobility, 'Rlf')
    rlfP = simParameters.Mobility.Rlf;
end
% Παράθυρα RLM: μέσος όρος του SINR σε 200 ms για το Qout και 100 ms για το Qin
% (TR 36.839 §5.2.1.3· TS 36.133 §7.6.2.1), σε βήματα· μέσος όρος σε dB όπως
% στο ns-3 5G-LENA (NrUePhy::RlfDetection).
nRlmOut = max(1, round(200 / (dtSecHys*1000)));
nRlmIn  = max(1, round(100 / (dtSecHys*1000)));
nRlmBuf = max(nRlmOut, nRlmIn) - 1;   % προηγούμενα βήματα που κρατιούνται
mob = struct('MinUsableDb', minUsableSinrDb, 'HysDb', hysDb, 'NTtt', nTtt, ...
    'QoutDb', rlfP.QoutDb, 'QinDb', rlfP.QinDb, 'N310', rlfP.N310, 'N311', rlfP.N311, ...
    'NT310', max(1, ceil(rlfP.T310Ms / (dtSecHys*1000))), 'NReport', 0);

%% ------------------ Εξισορρόπηση φόρτου ------------------
% MLB (TS 38.300 §15.5.1): offset στο A3 του MN ανάλογο της διαφοράς φόρτου
% (Nasri & Altman, arXiv:1307.1212), στρογγυλεμένο στο Q-OffsetRange (TS 38.331).
% Προσθήκη/αλλαγή SN (TS 37.340 §10.2): ο SN δέχεται αν φόρτος <= κατώφλι
% (Majamaa et al., WiMob 2022). Φόρτος: η τελευταία αναφορά (TS 38.423 §9.1.3.18).
mlbMaxOffsetDb = 6;
snAddLoadThr   = 0.9;
if isfield(simParameters, 'Mobility') && isfield(simParameters.Mobility, 'MlbMaxOffsetDb')
    mlbMaxOffsetDb = simParameters.Mobility.MlbMaxOffsetDb;
end
if isfield(simParameters, 'Mobility') && isfield(simParameters.Mobility, 'SnAddLoadThreshold')
    snAddLoadThr = simParameters.Mobility.SnAddLoadThreshold;
end

%% ------------------ Απόφαση handover με ML ------------------
% Σημεία απόφασης: όσο τρέχει το TTT (κατάσταση 2, TR 36.839 §5.2.1.3), στην
% είσοδο του A3 και ανά reportInterval (TS 38.331 ReportConfigNR). Ο σταθμός
% μαθαίνει τη μέτρηση από δεύτερη αναφορά A3 με TTT 0 ms (TS 38.331).
% Με μοντέλο: αν P(αποτυχία αν περιμένει το TTT) > κατώφλι, εντολή HO τώρα
% (handover execution timing, TR 37.817 §5.3.2.5· Too Late HO, §5.3.1).
% Mobility.MlGate: Model, Threshold, StatIdx (κενό = χωρίς ML).
% Mobility.ProbeSteps: reportInterval σε βήματα (και χωρίς ML, για τα δεδομένα).
mlGate = [];
if isfield(simParameters, 'Mobility') && isfield(simParameters.Mobility, 'MlGate')
    mlGate = simParameters.Mobility.MlGate;
end
hasMl = ~isempty(mlGate);
% Ιστορικό της φιλτραρισμένης μέτρησης (t, t-1 s, t-2 s) για τα χαρακτηριστικά.
histW   = 2*round(1/dtSecHys) + 1;
histLag = (histW - 1)/2;
probeSteps = max(1, ceil(240 / (dtSecHys*1000)));   % reportInterval ms240
if isfield(simParameters, 'Mobility') && isfield(simParameters.Mobility, 'ProbeSteps')
    probeSteps = simParameters.Mobility.ProbeSteps;
end
mob.NReport = probeSteps;

%% ------------------ Μέτρηση: μέση τιμή και φίλτρο L3 ------------------
% Φίλτρο L3 (TS 38.331 §5.5.3.2) σε μέση τιμή 200 ms (TS 38.133 Πίν. 9.2.5.2-1).
%   Meas.NAvg: δείγματα ανά βήμα· Meas.L3Alpha: συντελεστής (1 = χωρίς φίλτρο)
measNAvgTerr = max(1, round(measParam(simParameters, 'NAvg',    1)));
measNAvgSat  = max(1, round(measParam(satParameters, 'NAvg',    1)));
% Ανά χρήστη (κατηγορίες ταχύτητας)· βαθμωτό = ίδιο για όλους.
if isscalar(measNAvgTerr), measNAvgTerr = repmat(measNAvgTerr, numUsers, 1); end
if isscalar(measNAvgSat),  measNAvgSat  = repmat(measNAvgSat,  numUsers, 1); end
l3Alpha      = min(max(measParam(simParameters, 'L3Alpha', 1), 0), 1);

%% ------------------ Αποθήκευση αποτελεσμάτων ------------------
bestNodeVec         = strings(numUsers,1);
bestNodeTypeVec     = strings(numUsers,1);
bestBsNodeVec       = strings(numUsers,1);   % καλύτερος BS
% Μία διαμόρφωση: πολυσυνδεσιμότητα MR-DC (TS 37.340). MN: ο κόμβος της απόφασης
% SINR + A3 σε όλους τους υποψηφίους (TN ή NTN, TR 38.821 §5.3.2)· SN: ο καλύτερος
% κόμβος του άλλου στρώματος. Με μοντέλο, η απόφαση HO του MN περνά από το ML.
polName = 'MultiConn';
% Ό,τι είδε το μοντέλο: τα στατικά χαρακτηριστικά και η ακολουθία των 2 s
% (histW βήματα x [SINR από, SINR προς, ανύψωση από, ανύψωση προς]).
nGateFeat           = numel(handoverFeatures()) + 4*(2*round(1/dtSecHys) + 1);
% Κατάσταση απόφασης ανά χρήστη:
%   Node/Pending/Count   MN (PCell), υποψήφιος του A3, βήματα επιβεβαίωσης
%   Wait                 1 μετά από αποτυχία HO με τον T310 να τρέχει: καμία νέα
%                        προσπάθεια ως τη λήξη ή τη διακοπή του T310 (TR 36.839 §5.4.1)
%   Prev/Stay            κόμβος πριν το τελευταίο HO και βήματα παραμονής (ping-pong)
%   Cause                πώς άλλαξε ο κόμβος ("HO", "RLF", "HOF", "")
%   Attempt              στόχος της εντολής HO του βήματος
%   Probe                στόχος του σημείου απόφασης του βήματος (κατάσταση 2)
%   HoFail               αποτυχία HO στο βήμα (TR 36.839 Ορ. 3)
%   Oos/Is/T310          μετρητές N310/N311 και βήματα του T310 (-1 = σταματημένος)
%   LoadNode/LoadRho     φόρτος ανά κόμβο (αναφορά φόρτου, TS 38.423 §9.1.3.18):
%                        FTP 3: χρήση PRB στο [0,1]· full buffer: εικονικός φόρτος
%   Queue                FTP 3: ουρά πακέτων ανά χρήστη [χρόνος άφιξης (s), bits που μένουν]
%   TimeS                χρόνος του βήματος (s)
%   PrbSum/PrbCnt        άθροισμα χρήσης PRB ανά κόμβο από την τελευταία αναφορά
%   NodeUse              χρήση PRB ανά κόμβο στο βήμα ([κελιά; δορυφόροι])
%   DonePkt              πακέτα που ολοκληρώθηκαν στο βήμα [χρήστης, ρυθμός (Mbps), καθυστέρηση (s)]
%   GateFeat             ό,τι είδε το μοντέλο (ML· NaN = δεν ρωτήθηκε)
%   Sn*                  ίδια κατάσταση για τον SN (PSCell)
newDecision = struct();
newDecision.(polName) = struct('Node', strings(numUsers,1), ...
    'Pending', strings(numUsers,1), 'Count', zeros(numUsers,1), 'Wait', zeros(numUsers,1), ...
    'Prev', strings(numUsers,1), 'Stay', zeros(numUsers,1), ...
    'Cause', strings(numUsers,1), 'Attempt', strings(numUsers,1), ...
    'Probe', strings(numUsers,1), 'HoFail', false(numUsers,1), ...
    'Oos', zeros(numUsers,1), 'Is', zeros(numUsers,1), 'T310', -ones(numUsers,1), ...
    'LoadNode', strings(0,1), 'LoadRho', zeros(0,1), 'LoadAge', 0, ...
    'SnNode', strings(numUsers,1), 'SnPending', strings(numUsers,1), ...
    'SnCount', zeros(numUsers,1), 'SnWait', zeros(numUsers,1), ...
    'SnOos', zeros(numUsers,1), 'SnIs', zeros(numUsers,1), 'SnT310', -ones(numUsers,1), ...
    'SnCause', strings(numUsers,1), ...
    'Queue', {repmat({zeros(0,2)}, numUsers, 1)}, 'TimeS', 0, ...
    'PrbSum', zeros(0,1), 'PrbCnt', 0, 'DonePkt', zeros(0,3), 'NodeUse', zeros(0,1));
if hasMl
    newDecision.(polName).GateFeat = nan(numUsers, nGateFeat);
end
hasPrevDecision = ~isempty(prevDecision);

% Βάρος παρεμβολής κάθε κόμβου ([κελιά; δορυφόροι]): η πιθανότητα να
% χρησιμοποιεί το ίδιο PRB = ο φόρτος του (Nasri & Altman, εξ. 1)· εδώ η χρήση
% PRB του προηγούμενου βήματος. Full buffer (ή πρώτο βήμα): 1, πλήρης ισχύς.
interfW = ones(numBs + numSats, 1);
if isFtp && hasPrevDecision && numel(prevDecision.(polName).NodeUse) == numBs + numSats
    interfW = prevDecision.(polName).NodeUse;
end
interfWBs  = interfW(1:numBs)';
interfWSat = interfW(numBs+1:end)';

% Μετρητές: HO, ping-pong, RLF, HOF (TR 36.839), HO νωρίτερα από το ML, διαδικασίες SN (TS 37.340).
hoCount = struct();
hoCount.(polName) = struct('TerrTerr', 0, 'TerrSat', 0, 'SatSat', 0, 'PingPong', 0, ...
    'RlfTerr', 0, 'RlfSat', 0, 'HoFail', 0, 'Early', 0, ...
    'SnAdd', 0, 'SnChange', 0, 'ScgFail', 0, 'SnRelease', 0);
bestDistanceVec     = nan(numUsers,1);
bestPathLossVec     = nan(numUsers,1);
bestSinrDbVec        = nan(numUsers,1);
capacityMbpsVec     = nan(numUsers,1);
nodePowerWattsVec   = nan(numUsers,1);
energyPerBitUJVec   = nan(numUsers,1);
bestElevationDegVec = nan(numUsers,1);
bestBsSinrDbVec      = nan(numUsers,1);
bestBsDistanceVec   = nan(numUsers,1);
bestBsPathLossVec   = nan(numUsers,1);
serviceStateVec     = strings(numUsers,1);
throughputMbpsVec   = zeros(numUsers,1);
bsUnavailReasonVec  = strings(numUsers,1);
satUnavailReasonVec = strings(numUsers,1);

% MN και SN ανά χρήστη ("" χωρίς SN).
polNodeVec   = strings(numUsers,1);
polSinrVec   = nan(numUsers,1);
polSnNodeVec = strings(numUsers,1);
polSnTypeVec = strings(numUsers,1);
polSnSinrVec = nan(numUsers,1);

% Η διάδοση ορίζεται ανά site· τα κελιά ενός site διαφέρουν μόνο στο κέρδος κεραίας.
pathLossMat       = nan(numUsers,numSites);
pLosMat           = nan(numUsers,numSites);
losMat            = false(numUsers,numSites);
losLatentMat      = zeros(numUsers,numSites);
sfMat             = nan(numUsers,numSites);
% Soft LOS (TR 38.901 §7.6.3.3): μία διεργασία σκίασης για κάθε κατάσταση.
sfLosMat          = zeros(numUsers,numSites);
sfNlosMat         = zeros(numUsers,numSites);
losSoftMat        = nan(numUsers,numSites);
useSoftLos = isfield(simParameters, 'SoftLos') && simParameters.SoftLos;
% sqrt(d_LOS/λ) της εξ. 7.6-18, με d_LOS = 50 m (απόσταση συσχέτισης LOS, Πίν. 7.6.3.1-2).
softLosK = sqrt(50 / (physconst('LightSpeed')/simParameters.CarrierFrequency));
snrDbMat          = nan(numUsers,numBs);   % χωρίς παρεμβολή
sinrDbMat         = nan(numUsers,numBs);
cellPathLossMat   = nan(numUsers,numBs);   % = απώλειες του site του κελιού
cellRange3DMat    = nan(numUsers,numBs);
% Καλύτερος δορυφόρος ανά χρήστη και SINR κάθε δορυφόρου.
satSlantRangeVec  = nan(numUsers,1);
satElevationVec   = nan(numUsers,1);
satPathLossVec    = nan(numUsers,1);
satSinrDbVec       = nan(numUsers,1);
satSinrDbMat      = -inf(numUsers,numSats);
satElevMat        = nan(numUsers,numSats);

hasPrevState = ~isempty(prevChannelState) && ...
    isfield(prevChannelState, 'LosLatent') && ...
    isequal(size(prevChannelState.IsLOS), [numUsers, numSites]) && ...
    (~useSoftLos || isfield(prevChannelState, 'SfLos_dB'));
% Κρυφές γκαουσιανές N(0,1) του δορυφορικού καναλιού ανά (χρήστη, δορυφόρο)·
% NaN = δορυφόρος εκτός ορίζοντα.
%   Shadowed Rician: σκίαση της LOS συνιστώσας.
%   TR 38.811: κατάσταση LOS, SF σε LOS, SF σε NLOS, K (χωριστές διεργασίες
%   LOS/NLOS, TR 38.901 §7.6.3.1· συσχέτιση SF-K 0, TR 38.811 Πίν. 6.7.2-xa).
hasPrevSatShadow = hasPrevState && isfield(prevChannelState, 'SatShadowLatent') && ...
    isequal(size(prevChannelState.SatShadowLatent), [numUsers, numSats]);
satShadowLatentMat = nan(numUsers,numSats);
hasPrevSat811 = hasPrevState && isfield(prevChannelState, 'SatLosLatent') && ...
    isequal(size(prevChannelState.SatLosLatent), [numUsers, numSats]);
satLosLatentMat    = nan(numUsers,numSats);
satSfLosLatentMat  = nan(numUsers,numSats);
satSfNlosLatentMat = nan(numUsers,numSats);
satKLatentMat      = nan(numUsers,numSats);
satIsLosMat        = false(numUsers,numSats);   % διαγνωστικό (κατάσταση LOS της ζεύξης)

% Κατάσταση φίλτρου L3 ανά υποψήφιο (NaN = καμία μέτρηση).
hasPrevFilt = hasPrevState && isfield(prevChannelState, 'FiltSinrBs_dB') && ...
    isequal(size(prevChannelState.FiltSinrBs_dB), [numUsers, numBs]) && ...
    isequal(size(prevChannelState.FiltSinrSat_dB), [numUsers, numSats]);
if hasPrevFilt
    prevFiltBs  = prevChannelState.FiltSinrBs_dB;
    prevFiltSat = prevChannelState.FiltSinrSat_dB;
else
    prevFiltBs  = nan(numUsers, numBs);
    prevFiltSat = nan(numUsers, numSats);
end
filtSinrBsMat  = nan(numUsers, numBs);
filtSinrSatMat = nan(numUsers, numSats);

% SINR των προηγούμενων βημάτων για τα παράθυρα RLM (NaN = καμία τιμή),
% [παλαιότερο ... πιο πρόσφατο] x χρήστες x κόμβοι.
if hasPrevState && isfield(prevChannelState, 'RlmSinrBs_dB') && ...
        isequal(size(prevChannelState.RlmSinrBs_dB, [1 2 3]), [nRlmBuf, numUsers, numBs]) && ...
        isequal(size(prevChannelState.RlmSinrSat_dB, [1 2 3]), [nRlmBuf, numUsers, numSats])
    rlmBufBs  = prevChannelState.RlmSinrBs_dB;
    rlmBufSat = prevChannelState.RlmSinrSat_dB;
else
    rlmBufBs  = nan(nRlmBuf, numUsers, numBs);
    rlmBufSat = nan(nRlmBuf, numUsers, numSats);
end

% Ιστορικό μετρήσεων (μόνο *ML).
if hasMl
    if hasPrevFilt && isfield(prevChannelState, 'HistStep')
        histBs   = prevChannelState.HistFiltBs;
        histSat  = prevChannelState.HistFiltSat;
        histElev = prevChannelState.HistElev;
        histStep = prevChannelState.HistStep + 1;
    else
        histBs   = nan(histW, numUsers, numBs);
        histSat  = nan(histW, numUsers, numSats);
        histElev = nan(histW, numUsers, numSats);
        histStep = 1;
    end
end

lambdaSat    = physconst('LightSpeed') / satParameters.CarrierFrequency;
noiseSatLinW = 10^(noisePowerSAT_dBW/10);
% Soft LOS του δορυφόρου (TR 38.901 εξ. 7.6-18), d_LOS του σεναρίου.
if satChannelModel == "38.811"
    softLosKSat = sqrt(ntnTab.DcorrLosM / lambdaSat);
end

%% ------------------ Επιλογή Καλύτερου Κόμβου (βάσει SINR) ------------------
useWrapAround = isfield(simParameters, 'BsImageGeo') && ~isempty(simParameters.BsImageGeo);
if useWrapAround
    bsImageGeo = simParameters.BsImageGeo;
end

% Γεωμετρία και απώλειες διανυσματικά· στον βρόχο μένουν οι κληρώσεις.
uLat  = user_geo(:,1);
uLon  = user_geo(:,2);
hUtV  = user_geo(:,3);
% Wrap-around: κάθε ζεύξη από το πλησιέστερο αντίγραφο του site.
if useWrapAround
    % Τα δύο πλησιέστερα αντίγραφα κάθε site με επίπεδη προσέγγιση (μόνο για
    % την επιλογή)· από αυτά, το πλησιέστερο με γεωδαιτική απόσταση.
    nImg     = size(bsImageGeo, 2);
    siteIdxM = repmat(1:numSites, numUsers, 1);
    oneM     = ones(numUsers, numSites);
    dApprox  = ((uLon - reshape(bsImageGeo(:,:,2), 1, []))*cosd(mean(uLat))).^2 + ...
               (uLat - reshape(bsImageGeo(:,:,1), 1, [])).^2;
    [~, ordImg] = sort(reshape(dApprox, numUsers, numSites, nImg), 3);
    nTry  = min(2, nImg);
    gdTry = zeros(numUsers, numSites, nTry);
    for t = 1:nTry
        imgT = ordImg(:,:,t);
        gdTry(:,:,t) = distance(repmat(uLat, 1, numSites), repmat(uLon, 1, numSites), ...
            bsImageGeo(sub2ind(size(bsImageGeo), siteIdxM, imgT, oneM)), ...
            bsImageGeo(sub2ind(size(bsImageGeo), siteIdxM, imgT, 2*oneM)), wgs84);
    end
    [gdAll, tBest] = min(gdTry, [], 3);
    nearImgAll = ordImg(:,:,1);
    if nTry > 1
        img2 = ordImg(:,:,2);
        nearImgAll(tBest == 2) = img2(tBest == 2);
    end
else
    gdAll = distance(repmat(siteGeo(:,1)', numUsers, 1), repmat(siteGeo(:,2)', numUsers, 1), ...
        repmat(uLat, 1, numSites), repmat(uLon, 1, numSites), wgs84);
end
% Γεωδαιτική απόσταση και φυσικά ύψη (όχι ENU).
groundDistanceMat = gdAll;
range3DMat        = hypot(gdAll, siteGeo(:,3)' - hUtV);
% Πεδίο ισχύος UMa/UMi (TR 38.901 Πίν. 7.4.1-1)· εκτός ορίων το SINR μένει NaN.
validLinkMat = isValidTerrestrialLink(gdAll, repmat(hUtV, 1, numSites), simParameters.CarrierFrequency);
% Πιθανότητα LOS κάθε ζεύξης (TR 38.901 §7.4.2).
pLosAll = losProbability38901(gdAll, repmat(hUtV, 1, numSites), simParameters.PathLoss.Scenario);
% Απώλειες LOS και NLOS κάθε έγκυρης ζεύξης.
plLosMat  = nan(numUsers, numSites);  sfSigmaLosMat  = nan(numUsers, numSites);
plNlosMat = nan(numUsers, numSites);  sfSigmaNlosMat = nan(numUsers, numSites);
for b = 1:numSites
    iv = find(validLinkMat(:,b));
    if isempty(iv)
        continue;
    end
    txPosition = [0; 0; siteGeo(b,3)];
    rxPosition = [gdAll(iv,b)'; zeros(1, numel(iv)); hUtV(iv)'];
    [pl, sg] = nrPathLoss(simParameters.PathLoss, simParameters.CarrierFrequency, ...
        true(1, numel(iv)), txPosition, rxPosition);
    plLosMat(iv,b) = pl';  sfSigmaLosMat(iv,b) = sg';
    [pl, sg] = nrPathLoss(simParameters.PathLoss, simParameters.CarrierFrequency, ...
        false(1, numel(iv)), txPosition, rxPosition);
    plNlosMat(iv,b) = pl'; sfSigmaNlosMat(iv,b) = sg';
end
% Αζιμούθιο site -> χρήστη (από βορρά, δεξιόστροφα) για την κεραία τομέα.
if sectorized
    if useWrapAround
        siteIdxM = repmat(1:numSites, numUsers, 1);
        imgLatM = bsImageGeo(sub2ind(size(bsImageGeo), siteIdxM, nearImgAll, ones(numUsers, numSites)));
        imgLonM = bsImageGeo(sub2ind(size(bsImageGeo), siteIdxM, nearImgAll, 2*ones(numUsers, numSites)));
    else
        imgLatM = repmat(siteGeo(:,1)', numUsers, 1);
        imgLonM = repmat(siteGeo(:,2)', numUsers, 1);
    end
    [~, azNorthAll] = distance(imgLatM, imgLonM, repmat(uLat, 1, numSites), ...
        repmat(uLon, 1, numSites), wgs84);
end
% Μετακίνηση κάθε χρήστη από το προηγούμενο βήμα (συσχέτιση της σκίασης).
if hasPrevState
    userMoveAll = distance(prevChannelState.UserGeo(:,1), prevChannelState.UserGeo(:,2), ...
        uLat, uLon, wgs84);
else
    userMoveAll = inf(numUsers, 1);   % καμία προηγούμενη κατάσταση -> ανεξάρτητο δείγμα
end
% Ανύψωση και απόσταση κάθε δορυφόρου από κάθε χρήστη.
satElevAll  = nan(numUsers, numSats);
satRangeAll = nan(numUsers, numSats);
for k = actSat
    [~, satElevAll(:,k), satRangeAll(:,k)] = geodetic2aer( ...
        repmat(sat_geo(k,1), numUsers, 1), repmat(sat_geo(k,2), numUsers, 1), ...
        repmat(sat_geo(k,3), numUsers, 1), uLat, uLon, hUtV, wgs84);
end
cellNames = "BS" + string((1:numBs)');
satNames  = "SAT-" + string((1:numSats)');

% Οι κληρώσεις του καναλιού γίνονται για όλες τις ζεύξεις μαζί (πίνακες
% χρήστες x site / χρήστες x δορυφόροι)· κάθε ζεύξη έχει τις δικές της
% ανεξάρτητες τιμές, όπως και ανά ζεύξη. Οι άκυρες ζεύξεις αγνοούνται.

%% ===== Επίγειοι υποψήφιοι =====
vL = validLinkMat;
% Κατάσταση LOS με χωρική συνέπεια (TR 38.901 §7.4.2, §7.6.3.3), συσχέτιση 50 m.
zLosT = randn(numUsers, numSites);
if hasPrevState
    rLos = exp(-userMoveAll / 50);
    losLatentMat = rLos .* prevChannelState.LosLatent + sqrt(1 - rLos.^2) .* zLosT;
else
    losLatentMat = zLosT;
end
losLatentMat(~vL) = 0;
losMat = vL & (0.5*erfc(-losLatentMat/sqrt(2)) < pLosAll);   % γκαουσιανή -> ομοιόμορφη
pLosMat(vL) = pLosAll(vL);
% Πλήθος δειγμάτων της μέτρησης ανά ζεύξη (κατηγορία ταχύτητας του χρήστη).
nAvgTerrLink = repmat(measNAvgTerr, 1, numSites);

if useSoftLos
    % Soft LOS (TR 38.901 §7.6.3.3, εξ. 7.6-18/19): μία διεργασία σκίασης ανά κατάσταση,
    % AR(1) με το προηγούμενο βήμα (εξ. 7.4-5).
    losSoftMat = 0.5 + atan(softLosK*(-losLatentMat + sqrt(2)*erfinv(2*pLosAll - 1)))/pi;
    zSfL = randn(numUsers, numSites);
    zSfN = randn(numUsers, numSites);
    if hasPrevState
        rhoL = shadowFadingCorrelation(userMoveAll, simParameters.PathLoss.Scenario, true);
        rhoN = shadowFadingCorrelation(userMoveAll, simParameters.PathLoss.Scenario, false);
        sfLosMat  = rhoL .* prevChannelState.SfLos_dB  + sqrt(1 - rhoL.^2) .* sfSigmaLosMat  .* zSfL;
        sfNlosMat = rhoN .* prevChannelState.SfNlos_dB + sqrt(1 - rhoN.^2) .* sfSigmaNlosMat .* zSfN;
    else
        sfLosMat  = sfSigmaLosMat  .* zSfL;
        sfNlosMat = sfSigmaNlosMat .* zSfN;
    end
    % Γρήγορες διαλείψεις Rician (LOS) και Rayleigh (NLOS), μέσος όρος NAvg δειγμάτων.
    fadeL = nan(numUsers, numSites);  fadeN = nan(numUsers, numSites);
    fadeL(vL) = smallScaleFadingDb(true(nnz(vL),1),  terrKdBLos, nAvgTerrLink(vL));
    fadeN(vL) = smallScaleFadingDb(false(nnz(vL),1), terrKdBLos, nAvgTerrLink(vL));
    plL = plLosMat  + sfLosMat  - fadeL;
    plN = plNlosMat + sfNlosMat - fadeN;
    pathLossMat = -10*log10(losSoftMat.*10.^(-plL/10) + (1 - losSoftMat).*10.^(-plN/10));
    sfLosMat(~vL) = 0;  sfNlosMat(~vL) = 0;
    losSoftMat(~vL) = NaN;  pathLossMat(~vL) = NaN;
    sfMat = losMat.*sfLosMat + (~losMat).*sfNlosMat;   % διαγνωστικό
else
    % Σκίαση log-normal (TR 38.901 §7.4.1), AR(1) με το προηγούμενο βήμα (§7.4.4)
    % όταν η κατάσταση LOS δεν άλλαξε.
    sigmaSfMat = sfSigmaNlosMat;  sigmaSfMat(losMat) = sfSigmaLosMat(losMat);
    plMean     = plNlosMat;       plMean(losMat)     = plLosMat(losMat);
    zSf   = randn(numUsers, numSites);
    sfMat = sigmaSfMat .* zSf;
    if hasPrevState
        rho   = shadowFadingCorrelation(userMoveAll, simParameters.PathLoss.Scenario, losMat);
        corrM = losMat == prevChannelState.IsLOS;
        sfCorr = rho .* prevChannelState.ShadowFading_dB + sqrt(1 - rho.^2) .* sigmaSfMat .* zSf;
        sfMat(corrM) = sfCorr(corrM);
    end
    fade = nan(numUsers, numSites);
    fade(vL) = smallScaleFadingDb(losMat(vL), terrKdBLos, nAvgTerrLink(vL));
    pathLossMat = plMean + sfMat - fade;
    sfMat(~vL) = 0;  pathLossMat(~vL) = NaN;
end

%% ===== Λαμβανόμενη ισχύς ανά κελί (dBW) =====
% Κέρδος τομέα (TR 38.901 Πίν. 7.8-1)· χωρίς τομείς: σταθερό EIRP.
cellPathLossMat = pathLossMat(:, cellSite);
cellRange3DMat  = range3DMat(:, cellSite);
if sectorized
    phiSiteDeg   = 90 - azNorthAll;   % GCS: από ανατολή, αριστερόστροφα
    % Ζενιθιακή γωνία στο site (90° = οριζόντια, > 90° προς τα κάτω).
    thetaSiteDeg = 90 + atand((siteGeo(:,3)' - hUtV) ./ groundDistanceMat);
    phiCell = mod(phiSiteDeg(:, cellSite) - cellBoresightDeg' + 180, 360) - 180;
    gainDb  = bsSectorGainDb(thetaSiteDeg(:, cellSite), phiCell, simParameters.BsAntenna);
    rxDbW   = (simParameters.TxPower - 30) + gainDb - cellPathLossMat;
else
    rxDbW   = (simParameters.EIRP - 30) - cellPathLossMat;
end
snrDbMat = rxDbW - noisePowerBS_dBW;   % χωρίς παρεμβολή

%% ===== SINR ανά επίγειο υποψήφιο =====
% SINR = C/(I+N), reuse 1 (TR 38.821· M.2412-0 §8.4)· κάθε παρεμβάλλον
% κελί με βάρος τον φόρτο του (Nasri & Altman, εξ. 1).
noiseLinW = 10^(noisePowerBS_dBW/10);
rxPowLinW = 10.^(rxDbW/10);
rxPowLinW(~isfinite(rxPowLinW)) = 0;
intLinW   = rxPowLinW .* interfWBs;
vbM       = isfinite(cellPathLossMat);
sinrAll   = 10*log10(rxPowLinW ./ (noiseLinW + (sum(intLinW, 2) - intLinW)));
sinrDbMat(vbM) = sinrAll(vbM);
% Μέτρηση κινητικότητας (SS-SINR στα SSS, TS 38.215 §5.1.5): το SSB είναι το
% μόνο σήμα που εκπέμπεται πάντα (Trabelsi et al. §4.1), άρα παρεμβολή από
% όλα τα κελιά, φόρτος 100% (TR 36.839 §5.2.4 Σημ. 1, Πίν. 5.3.2.1).
measAll = 10*log10(rxPowLinW ./ (noiseLinW + (sum(rxPowLinW, 2) - rxPowLinW)));
% Φίλτρο L3 (TS 38.331 §5.5.3.2).
filtAll = l3Filter(measAll, prevFiltBs, l3Alpha);
filtSinrBsMat(vbM) = filtAll(vbM);

% Καλύτερο κελί: ο πρώτος με το μέγιστο SINR.
sinrForMax = sinrDbMat;  sinrForMax(~vbM) = -Inf;
[mxBsSinr, bBest] = max(sinrForMax, [], 2);
hasBs  = any(vbM, 2);
bBestLin = sub2ind([numUsers, numBs], (1:numUsers)', bBest);
userBestSinr      = -inf(numUsers,1);
userBestNode      = strings(numUsers,1);
userBestType      = strings(numUsers,1);
userBestDistance  = nan(numUsers,1);
userBestPathLoss  = nan(numUsers,1);
userBestElevation = nan(numUsers,1);
userBestSinr(hasBs)     = mxBsSinr(hasBs);
userBestNode(hasBs)     = cellNames(bBest(hasBs));
userBestType(hasBs)     = "Terrestrial";
userBestDistance(hasBs) = cellRange3DMat(bBestLin(hasBs));
userBestPathLoss(hasBs) = cellPathLossMat(bBestLin(hasBs));

% Καλύτερος BS, πριν τη σύγκριση με τους δορυφόρους.
bestBsNodeVec = userBestNode;
bestBsSinrDbVec(hasBs) = userBestSinr(hasBs);
bsUnavailReasonVec(hasBs & userBestSinr < minUsableSinrDb) = "BelowSinrFloor";
bsUnavailReasonVec(~hasBs) = "OutOfModelRange";
bestBsDistanceVec = userBestDistance;
bestBsPathLossVec = userBestPathLoss;

%% ===== Δορυφορικοί υποψήφιοι =====
% Πρώτα οι απώλειες όλων: το SINR του καθενός εξαρτάται από τους υπόλοιπους.
satPlMat    = inf(numUsers, numSats);   % Inf = δεν είναι ορατός
satRangeMat = nan(numUsers, numSats);
if ~isempty(actSat)
    A = actSat;
    satElevMat(:, A)  = satElevAll(:, A);
    satRangeMat(:, A) = satRangeAll(:, A);
    % Κρυφές μεταβλητές AR(1) με την κίνηση του χρήστη (TR 38.901 §7.6.3,
    % εξ. 7.4-5)· νέες τιμές όταν ο δορυφόρος μόλις ανέτειλε.
    if satChannelModel == "38.811"
        if hasPrevSat811
            zp = {prevChannelState.SatLosLatent(:,A), prevChannelState.SatSfLosLatent(:,A), ...
                  prevChannelState.SatSfNlosLatent(:,A), prevChannelState.SatKLatent(:,A)};
        else
            zp = repmat({nan(numUsers, numel(A))}, 1, 4);
        end
        satLosLatentMat(:,A)    = arLatent(zp{1}, userMoveAll, ntnTab.DcorrLosM);
        satSfLosLatentMat(:,A)  = arLatent(zp{2}, userMoveAll, ntnTab.DcorrSfLosM);
        satSfNlosLatentMat(:,A) = arLatent(zp{3}, userMoveAll, ntnTab.DcorrSfNlosM);
        satKLatentMat(:,A)      = arLatent(zp{4}, userMoveAll, ntnTab.DcorrKM);
    else
        if hasPrevSatShadow
            zp = prevChannelState.SatShadowLatent(:,A);
        else
            zp = nan(numUsers, numel(A));
        end
        satShadowLatentMat(:,A) = arLatent(zp, userMoveAll, satShadowDcorrM);
    end

    % Ορατές ζεύξεις: ανύψωση >= μάσκα.
    visIdx = find(satElevMat >= satParameters.MinElevationDeg);
    if ~isempty(visIdx)
        [visU, ~] = ind2sub([numUsers, numSats], visIdx);
        elevV = satElevMat(visIdx);
        % FSPL (TR 38.811 εξ. 6.6-2) + απόσβεση αερίων (§6.6.4). Βροχή/νέφη: αμελητέα
        % κάτω από 6 GHz (§6.6.5)· ιονοσφαιρικός σπινθηρισμός: 0 dB για γεωγραφικό
        % πλάτος 20°-60° (§6.6.6.1.4)· τροποσφαιρικός: μόνο πάνω από 6 GHz (§6.6.6.2).
        fsplGasV = fspl(satRangeMat(visIdx), lambdaSat) + ...
            gasAttenuationSlantP676(satParameters.CarrierFrequency, elevV);
        if satChannelModel == "38.811"
            % SF + CL (§6.6.2), LOS (§6.6.1), K (§6.7.2).
            [satPlMat(visIdx), satIsLosMat(visIdx)] = ntnLinkLoss38811(ntnTab, elevV, fsplGasV, ...
                satLosLatentMat(visIdx), satSfLosLatentMat(visIdx), satSfNlosLatentMat(visIdx), ...
                satKLatentMat(visIdx), measNAvgSat(visU), useSoftLos, softLosKSat);
        else
            % Shadowed Rician με χρονική συσχέτιση της σκίασης (ανάλυση ευαισθησίας).
            for j = 1:numel(visIdx)
                if isfield(satParameters, 'ShadowingState') && ~isempty(satParameters.ShadowingState)
                    [b0, mNak, omega] = shadowedRicianStateParams(satParameters.ShadowingState);
                else
                    elevClamped = min(max(elevV(j), satFadeElevRangeDeg(1)), satFadeElevRangeDeg(2));
                    [b0, mNak, omega] = shadowedRicianElevParams(elevClamped);
                end
                uShadow = 0.5*erfc(-satShadowLatentMat(visIdx(j))/sqrt(2));   % γκαουσιανή -> ομοιόμορφη
                satPlMat(visIdx(j)) = fsplGasV(j) - ...
                    shadowedRicianFadingDb(b0, mNak, omega, measNAvgSat(visU(j)), uShadow);
            end
        end
    end

    % Παρεμβολή μόνο από ορατές δέσμες της ίδιας ζώνης (TR 38.821 §6.1.1.1).
    satRxLinW = 10.^(((satParameters.EIRP - 30) - satPlMat)/10);   % PL = Inf -> 0
    for g = unique(satSubBand(A))'
        kg  = A(satSubBand(A) == g);
        rx  = satRxLinW(:, kg);
        rxW = rx .* interfWSat(kg);   % βάρος: φόρτος (Nasri & Altman, εξ. 1)
        sinrG = 10*log10(rx ./ (noiseSatLinW + (sum(rxW, 2) - rxW)));
        % Μέτρηση κινητικότητας: SSB όλων των δεσμών, φόρτος 100% (όπως στα κελιά).
        measG = 10*log10(rx ./ (noiseSatLinW + (sum(rx, 2) - rx)));
        filtG = l3Filter(measG, prevFiltSat(:, kg), l3Alpha);
        fin   = isfinite(satPlMat(:, kg));
        sinrOut = -inf(numUsers, numel(kg));  sinrOut(fin) = sinrG(fin);
        filtOut = nan(numUsers, numel(kg));   filtOut(fin) = filtG(fin);
        satSinrDbMat(:, kg)   = sinrOut;
        filtSinrSatMat(:, kg) = filtOut;
    end
end

% Καλύτερος δορυφόρος: ο ορατός με το μέγιστο SINR, αλλιώς με τη μέγιστη ανύψωση.
anyVisSat = any(isfinite(satPlMat), 2);
[~, kBestSinr] = max(satSinrDbMat, [], 2);
[~, kBestElev] = max(satElevMat, [], 2);
kBest = kBestElev;  kBest(anyVisSat) = kBestSinr(anyVisSat);
satUnavailReasonVec(~anyVisSat) = "NotVisible";
kBestLin = sub2ind([numUsers, numSats], (1:numUsers)', kBest);
satSlantRangeVec = satRangeMat(kBestLin);
satElevationVec  = satElevMat(kBestLin);
satPathLossVec   = satPlMat(kBestLin);
satSinrDbVec     = satSinrDbMat(kBestLin);
satUnavailReasonVec(satUnavailReasonVec == "" & satSinrDbVec < minUsableSinrDb) = "BelowSinrFloor";

satBetter = satSinrDbVec > userBestSinr;
userBestSinr(satBetter)      = satSinrDbVec(satBetter);
userBestNode(satBetter)      = satNames(kBest(satBetter));
userBestType(satBetter)      = "Satellite";
userBestDistance(satBetter)  = satSlantRangeVec(satBetter);
userBestPathLoss(satBetter)  = satPathLossVec(satBetter);
userBestElevation(satBetter) = satElevationVec(satBetter);

% Φόρτος κάθε κόμβου από την τελευταία αναφορά (0 αν δεν αναφέρθηκε) και ο
% κόμβος του MN κάθε χρήστη στο προηγούμενο βήμα (0 = κανένας)· μία φορά ανά βήμα.
allNodeNames = [cellNames; satNames];
typeLabels   = ["Terrestrial"; "Satellite"];
if hasPrevDecision
    loadAll = zeros(numBs + numSats, 1);
    [tfL, locL] = ismember(prevDecision.(polName).LoadNode, allNodeNames);
    loadAll(locL(tfL)) = prevDecision.(polName).LoadRho(tfL);
    [~, prevMnIdx] = ismember(prevDecision.(polName).Node, allNodeNames);
end

for u = 1:numUsers
    %% ===== Απόφαση MN και SN (A3, RLF) =====
    % Υποψήφιοι: τα κελιά εντός πεδίου ισχύος και οι ορατοί δορυφόροι.
    vbU = isfinite(sinrDbMat(u,:));
    vsU = isfinite(satSinrDbMat(u,:));
    nB = nnz(vbU);  nS = nnz(vsU);
    nCand = nB + nS;
    candNode = [cellNames(vbU); satNames(vsU)];
    candType = typeLabels(1 + [false(nB,1); true(nS,1)]);
    candSinr = [sinrDbMat(u,vbU)'; satSinrDbMat(u,vsU)'];
    candSinrMeas = [filtSinrBsMat(u,vbU)'; filtSinrSatMat(u,vsU)'];
    candDist = [cellRange3DMat(u,vbU)'; satRangeMat(u,vsU)'];
    candPl   = [cellPathLossMat(u,vbU)'; satPlMat(u,vsU)'];
    candElev = [nan(nB,1); satElevMat(u,vsU)'];
    % SINR των παραθύρων RLM ανά υποψήφιο (Qout: 200 ms, Qin: 100 ms).
    candHist = [reshape(rlmBufBs(:,u,vbU), nRlmBuf, nB), reshape(rlmBufSat(:,u,vsU), nRlmBuf, nS)];
    candRlm  = struct('Out', rlmWindowDb(candHist, candSinr, nRlmOut), ...
                      'In',  rlmWindowDb(candHist, candSinr, nRlmIn));

    isTerr = (candType == "Terrestrial");
    isSat  = (candType == "Satellite");

    keepMask = true(nCand,1);

    pN = ""; pPrev = ""; pStay = 0;
    st = struct('Node', "", 'Pending', "", 'Count', 0, 'Wait', 0, 'Oos', 0, 'Is', 0, 'T310', -1);
    if hasPrevDecision
        pd = prevDecision.(polName);
        pN = pd.Node(u);
        pPrev = pd.Prev(u);
        pStay = pd.Stay(u);
        st = struct('Node', pN, 'Pending', pd.Pending(u), 'Count', pd.Count(u), ...
            'Wait', pd.Wait(u), 'Oos', pd.Oos(u), 'Is', pd.Is(u), 'T310', pd.T310(u));
    end

    % Φόρτος κάθε υποψηφίου από την τελευταία αναφορά (0 αν δεν αναφέρθηκε).
    candRho = zeros(nCand,1);
    if hasPrevDecision
        candRho = [loadAll(find(vbU)); loadAll(numBs + find(vsU))];
    end
    % MLB: offset κάθε υποψηφίου ως προς τον MN (0 για τον ίδιο τον MN).
    % Φόρτος χ = PRB σε χρήση / συνολικά PRB, στο [0,1] (Nasri & Altman §2.1·
    % PRB usage 0..100, TS 38.423 §9.2.2.50, TS 38.314 §4.2.1.6): τα PRB
    % που χρειάζονται για τον στόχο, έως το σύνολο, άρα min(ρ, 1).
    candOffsetDb = zeros(nCand,1);
    if hasPrevDecision && pN ~= "" && pN ~= "None"
        chiServ = 0;
        if prevMnIdx(u) > 0
            chiServ = min(loadAll(prevMnIdx(u)), 1);
        end
        x = chiServ - min(candRho, 1);
        candOffsetDb = quantizeQOffsetDb(mlbMaxOffsetDb * x);
        candOffsetDb(candNode == pN) = 0;
    end

    % Με ML: δεδομένα για τα χαρακτηριστικά της απόφασης (mlGateDecision).
    gateCtx = [];
    if hasMl && hasPrevDecision
        gateCtx = struct('Gate', mlGate, 'User', u, 'Step', histStep, ...
            'W', histW, 'Lag', histLag, 'DtS', dtSecHys, 'NumUsers', numUsers, ...
            'HistBs', histBs, 'HistSat', histSat, 'HistElev', histElev, ...
            'FiltBs', filtSinrBsMat(u,:), 'FiltSat', filtSinrSatMat(u,:), ...
            'Elev', satElevMat(u,:), 'Dist', cellRange3DMat(u,:), ...
            'Prev', pPrev, 'Stay', pStay, 'PrevNodes', pd.Node, ...
            'LoadNode', pd.LoadNode, 'LoadRho', pd.LoadRho);
    end

    [ci, st, ev] = mobilityStep(candNode, candSinr, candSinrMeas, keepMask, ...
        st, mob, gateCtx, candOffsetDb, candRlm);

    % ci = 0: εκτός κάλυψης ή εξυπηρετών χωρίς SINR (T310).
    selNode = st.Node;
    if ci > 0
        selType = candType(ci); selSinr = candSinr(ci);
    elseif selNode == "None"
        selType = "Outage"; selSinr = NaN;
    else
        selSinr = NaN;
        if startsWith(selNode, "SAT")
            selType = "Satellite";
        else
            selType = "Terrestrial";
        end
    end
    newDecision.(polName).Node(u)    = selNode;
    newDecision.(polName).Pending(u) = st.Pending;
    newDecision.(polName).Count(u)   = st.Count;
    newDecision.(polName).Wait(u)    = st.Wait;
    newDecision.(polName).Oos(u)     = st.Oos;
    newDecision.(polName).Is(u)      = st.Is;
    newDecision.(polName).T310(u)    = st.T310;
    newDecision.(polName).Cause(u)   = ev.Cause;
    newDecision.(polName).Attempt(u) = ev.Target;
    newDecision.(polName).Probe(u)   = ev.Probe;
    newDecision.(polName).HoFail(u)  = ev.HoFail;
    if ~isempty(ev.GateFeat)
        newDecision.(polName).GateFeat(u,:) = ev.GateFeat;
    end
    hoCount.(polName).Early = hoCount.(polName).Early + ev.Early;
    if ev.Rlf
        if startsWith(pN, "SAT")
            hoCount.(polName).RlfSat = hoCount.(polName).RlfSat + 1;
        else
            hoCount.(polName).RlfTerr = hoCount.(polName).RlfTerr + 1;
        end
    end
    hoCount.(polName).HoFail = hoCount.(polName).HoFail + ev.HoFail;

    % HO = επιτυχής A3 (TR 36.839 Ορισμός 6), όχι επανεγκατάσταση.
    if ev.Cause == "HO"
        fromSat = startsWith(pN, "SAT");
        toSat   = startsWith(selNode, "SAT");
        if ~fromSat && ~toSat
            hoType = 'TerrTerr';
        elseif fromSat && toSat
            hoType = 'SatSat';
        else
            hoType = 'TerrSat';
        end
        hoCount.(polName).(hoType) = hoCount.(polName).(hoType) + 1;
        % Ping-pong (TR 36.839 Ορισμός 5).
        if selNode == pPrev && (pStay + 1) <= ppMaxStaySteps
            hoCount.(polName).PingPong = hoCount.(polName).PingPong + 1;
        end
        newDecision.(polName).Prev(u) = pN;
        newDecision.(polName).Stay(u) = 0;
    elseif ev.Cause == "" && selNode ~= "None" && selNode == pN
        newDecision.(polName).Prev(u) = pPrev;
        newDecision.(polName).Stay(u) = pStay + 1;
    end
    % Αλλιώς η παραμονή ξεκινά από την αρχή (TR 36.839 §5.2.2).

    % Ο MN (όχι κατ' ανάγκη ο καλύτερος κόμβος).
    if selNode == "None"
        % Εκτός κάλυψης: διαγνωστικά του καλύτερου υποψηφίου.
        bestNodeVec(u)         = "None";
        bestNodeTypeVec(u)     = "Outage";
        bestDistanceVec(u)     = userBestDistance(u);
        bestPathLossVec(u)     = userBestPathLoss(u);
        bestSinrDbVec(u)       = userBestSinr(u);
        bestElevationDegVec(u) = userBestElevation(u);
    elseif ci > 0
        bestNodeVec(u)         = candNode(ci);
        bestNodeTypeVec(u)     = candType(ci);
        bestDistanceVec(u)     = candDist(ci);
        bestPathLossVec(u)     = candPl(ci);
        bestSinrDbVec(u)       = candSinr(ci);
        bestElevationDegVec(u) = candElev(ci);
    else
        bestNodeVec(u)         = selNode;
        bestNodeTypeVec(u)     = selType;
        bestDistanceVec(u)     = NaN;
        bestPathLossVec(u)     = NaN;
        bestSinrDbVec(u)       = NaN;
        bestElevationDegVec(u) = NaN;
    end
    polNodeVec(u) = selNode;
    polSinrVec(u) = selSinr;

    % ---- SN (PSCell) της πολυσυνδεσιμότητας (TS 37.340 §10.2, §10.4, §10.5) ----
    stS = struct('Node', "", 'Pending', "", 'Count', 0, 'Wait', 0, 'Oos', 0, 'Is', 0, 'T310', -1);
    if hasPrevDecision
        stS = struct('Node', pd.SnNode(u), 'Pending', pd.SnPending(u), ...
            'Count', pd.SnCount(u), 'Wait', pd.SnWait(u), 'Oos', pd.SnOos(u), ...
            'Is', pd.SnIs(u), 'T310', pd.SnT310(u));
    end
    hadSn = stS.Node ~= "" && stS.Node ~= "None";
    ciS = 0; evS = struct('Cause', "", 'Rlf', false);
    if selNode == "" || selNode == "None"
        % Χωρίς MN δεν υπάρχει SN (MR-DC, TS 37.340 §4.1).
        hoCount.(polName).SnRelease = hoCount.(polName).SnRelease + hadSn;
        stS = struct('Node', "", 'Pending', "", 'Count', 0, 'Wait', 0, 'Oos', 0, 'Is', 0, 'T310', -1);
    else
        mnSat = startsWith(selNode, "SAT");
        if hadSn && startsWith(stS.Node, "SAT") == mnSat
            % Ο MN πέρασε στο στρώμα του SN: αποδέσμευση του SN (§10.4).
            hoCount.(polName).SnRelease = hoCount.(polName).SnRelease + 1;
            stS = struct('Node', "", 'Pending', "", 'Count', 0, 'Wait', 0, 'Oos', 0, 'Is', 0, 'T310', -1);
            hadSn = false;
        end
        if mnSat
            snMask = isTerr;
        else
            snMask = isSat;
        end
        % Έλεγχος φόρτου: νέος SN μόνο με φόρτο <= κατώφλι (ο τρέχων SN μένει).
        snMask = snMask & (candRho <= snAddLoadThr | candNode == stS.Node);
        % Προσθήκη (§10.2): ο καλύτερος χρησιμοποιήσιμος (>= MCS 0)· αλλαγή (§10.5):
        % A3 με τις ίδιες τιμές (SpCell = PCell ή PSCell, TS 38.331 §5.5.4.4)·
        % αποτυχία SCG: RLF του PSCell (TS 38.331 §5.3.10).
        [ciS, stS, evS] = mobilityStep(candNode, candSinr, candSinrMeas, snMask, ...
            stS, mob, [], [], candRlm);
        hoCount.(polName).SnChange = hoCount.(polName).SnChange + (evS.Cause == "HO");
        hoCount.(polName).ScgFail  = hoCount.(polName).ScgFail + evS.Rlf;
        hoCount.(polName).SnAdd    = hoCount.(polName).SnAdd + ...
            (~hadSn && stS.Node ~= "" && stS.Node ~= "None");
    end
    newDecision.(polName).SnNode(u)    = stS.Node;
    newDecision.(polName).SnPending(u) = stS.Pending;
    newDecision.(polName).SnCount(u)   = stS.Count;
    newDecision.(polName).SnWait(u)    = stS.Wait;
    newDecision.(polName).SnOos(u)     = stS.Oos;
    newDecision.(polName).SnIs(u)      = stS.Is;
    newDecision.(polName).SnT310(u)    = stS.T310;
    newDecision.(polName).SnCause(u)   = evS.Cause;
    if ciS > 0
        polSnNodeVec(u) = stS.Node;
        polSnTypeVec(u) = candType(ciS);
        polSnSinrVec(u) = candSinr(ciS);
    elseif stS.Node ~= "" && stS.Node ~= "None"
        % SN χωρίς μέτρηση (T310 σε εξέλιξη): κανένας ρυθμός από αυτόν.
        polSnNodeVec(u) = stS.Node;
        polSnTypeVec(u) = ternaryStr(startsWith(stS.Node, "SAT"), "Satellite", "Terrestrial");
    end
end

%% ------------------ Κατανομή πόρων, χωρητικότητα, ενέργεια ------------------
% maxSe: μέγιστη φασματική απόδοση NR με 256QAM (MCS 27, R = 948/1024, TS 38.214 Πίν. 5.1.3.1-2·
% QPSK έως 256QAM, TR 38.802).
alloc = struct('BW_bs', BW_bs, 'pOutPerChainW', pOutPerChainW, ...
               'targetNormalizedSe', targetNormalizedSe, 'numBs', numBs, ...
               'maxSe', 7.4063, 'minUsableDb', minUsableSinrDb);

% FTP 3: αφίξεις του βήματος (στην αρχή του) στην ουρά κάθε χρήστη.
if hasPrevDecision
    tNow = prevDecision.(polName).TimeS + dtSecHys;
else
    tNow = 0;
end
newDecision.(polName).TimeS = tNow;
queue = newDecision.(polName).Queue;
if isFtp
    if hasPrevDecision
        queue = prevDecision.(polName).Queue;
    end
    nArr = poissonRand(traffic.LambdaPerS * dtSecHys, numUsers);
    for u = find(nArr > 0)'
        queue{u} = [queue{u}; repmat([tNow, traffic.PacketBits], nArr(u), 1)];
    end
    bufBits = cellfun(@(q) sum(q(:,2)), queue);
else
    bufBits = inf(numUsers,1);   % full buffer
end

% Ρυθμός ανά χρήστη = MN + SN (split bearer, TS 37.340 §4.2.2).
[capacityMbpsVec, throughputMbpsVec, serviceStateVec, nodePowerWattsVec, ...
 energyPerBitUJVec, networkEnergy, deliveredBits, useNode, useVal] = allocateAndTally(bestNodeVec, ...
    bestNodeTypeVec, bestSinrDbVec, simParameters, satParameters, alloc, ...
    polSnNodeVec, polSnTypeVec, polSnSinrVec, bufBits, dtSecHys);

% FTP 3: τα παραδοθέντα bits αδειάζουν την ουρά με σειρά άφιξης (FIFO).
% Ρυθμός πακέτου = μέγεθος / (ολοκλήρωση - άφιξη) (TR 36.872 Πίν. A.1-1).
donePkt = zeros(0,3);
if isFtp
    for u = find(deliveredBits > 0)'
        q = queue{u};
        rBps = capacityMbpsVec(u) * 1e6;
        left = deliveredBits(u);
        tDone = tNow;
        k = 0;
        while k < size(q,1) && left > 0
            need = q(k+1,2);
            if need <= left * (1 + 1e-9) + 1e-6
                left  = left - need;
                tDone = tDone + need / rBps;
                k = k + 1;
                delayS = tDone - q(k,1);
                donePkt(end+1,:) = [u, traffic.PacketBits / delayS * 1e-6, delayS]; %#ok<AGROW>
            else
                q(k+1,2) = need - left;
                left = 0;
            end
        end
        q(1:k,:) = [];
        queue{u} = q;
    end
end
newDecision.(polName).Queue   = queue;
newDecision.(polName).DonePkt = donePkt;

% Χρήση PRB ανά κόμβο στο βήμα (TS 38.314 §4.2.1.6: PRB σε χρήση / διαθέσιμα).
nodeUseAll = zeros(numel(allNodeNames), 1);
[tfU, locU] = ismember(useNode, allNodeNames);
nodeUseAll(locU(tfU)) = useVal(tfU);
newDecision.(polName).NodeUse = nodeUseAll;

%% ------------------ KPIs του βήματος ------------------
spectrumTerrMHz = BW_bs/1e6;
satVisible = any(isfinite(satSinrDbMat), 1)';
spectrumSatMHz = numel(unique(satSubBand(satVisible))) * satParameters.Bandwidth/1e6;
policyKpis = struct();
policyKpis.(polName) = policySummary(capacityMbpsVec, throughputMbpsVec, networkEnergy, numUsers, ...
    spectrumTerrMHz + spectrumSatMHz, hoCount.(polName), dtSecHys);
% Χρήση πόρων (TR 36.814 A.2.1.3.1): μέση στα κελιά· στους δορυφόρους με χρήστες.
policyKpis.(polName).RuTerr = mean(nodeUseAll(1:numBs));
satWithUe = ismember(satNames, [bestNodeVec; polSnNodeVec]);
if any(satWithUe)
    policyKpis.(polName).RuSat = mean(nodeUseAll(numBs + find(satWithUe)));
else
    policyKpis.(polName).RuSat = NaN;
end

% Περιοδική αναφορά φόρτου (TS 38.423 §9.1.3.18).
if isfield(simParameters, 'Mobility') && isfield(simParameters.Mobility, 'LoadReportPeriodMs')
    nLoadRep = max(1, round(simParameters.Mobility.LoadReportPeriodMs / (dtSecHys*1000)));
else
    nLoadRep = 1;
end
% Χρήση PRB: άθροισμα από την τελευταία αναφορά (μέση τιμή στην αναφορά).
prbSum = nodeUseAll;
prbCnt = 1;
if hasPrevDecision && numel(prevDecision.(polName).PrbSum) == numel(nodeUseAll)
    prbSum = prevDecision.(polName).PrbSum + nodeUseAll;
    prbCnt = prevDecision.(polName).PrbCnt + 1;
end
if hasPrevDecision && isfield(prevDecision.(polName), 'LoadAge') && ...
        prevDecision.(polName).LoadAge + 1 < nLoadRep
    newDecision.(polName).LoadNode = prevDecision.(polName).LoadNode;
    newDecision.(polName).LoadRho  = prevDecision.(polName).LoadRho;
    newDecision.(polName).LoadAge  = prevDecision.(polName).LoadAge + 1;
elseif isFtp
    % Μέση χρήση PRB από την προηγούμενη αναφορά ως και αυτό το βήμα.
    newDecision.(polName).LoadNode = allNodeNames;
    newDecision.(polName).LoadRho  = prbSum / prbCnt;
    newDecision.(polName).LoadAge  = 0;
    prbSum = zeros(size(prbSum)); prbCnt = 0;
else
    % Ζεύξεις MN και SN: και οι δύο καταναλώνουν πόρους του κόμβου.
    [ldNode, ldRho] = virtualLoad([polNodeVec; polSnNodeVec], [polSinrVec; polSnSinrVec], ...
        targetNormalizedSe, alloc.maxSe, minUsableSinrDb);
    newDecision.(polName).LoadNode = ldNode;
    newDecision.(polName).LoadRho  = ldRho;
    newDecision.(polName).LoadAge  = 0;
end
newDecision.(polName).PrbSum = prbSum;
newDecision.(polName).PrbCnt = prbCnt;

%% ------------------ Κατάσταση καναλιού για το επόμενο βήμα ------------------
newChannelState.UserGeo         = user_geo;
newChannelState.IsLOS           = losMat;
newChannelState.LosLatent       = losLatentMat;
newChannelState.SatShadowLatent = satShadowLatentMat;
newChannelState.SatLosLatent    = satLosLatentMat;
newChannelState.SatSfLosLatent  = satSfLosLatentMat;
newChannelState.SatSfNlosLatent = satSfNlosLatentMat;
newChannelState.SatKLatent      = satKLatentMat;
newChannelState.SatIsLOS        = satIsLosMat;
newChannelState.ShadowFading_dB = sfMat;
newChannelState.SfLos_dB        = sfLosMat;
newChannelState.SfNlos_dB       = sfNlosMat;
newChannelState.LosSoft         = losSoftMat;
newChannelState.FiltSinrBs_dB   = filtSinrBsMat;
newChannelState.FiltSinrSat_dB  = filtSinrSatMat;
% Παράθυρα RLM: το SINR αυτού του βήματος μπαίνει ως το πιο πρόσφατο.
if nRlmBuf > 0
    rlmBufBs  = cat(1, rlmBufBs(2:end,:,:),  reshape(sinrDbMat,    [1 numUsers numBs]));
    rlmBufSat = cat(1, rlmBufSat(2:end,:,:), reshape(satSinrDbMat, [1 numUsers numSats]));
end
newChannelState.RlmSinrBs_dB  = rlmBufBs;
newChannelState.RlmSinrSat_dB = rlmBufSat;
if hasMl
    slot = mod(histStep - 1, histW) + 1;
    histBs(slot,:,:)  = filtSinrBsMat;
    histSat(slot,:,:) = filtSinrSatMat;
    histElev(slot,:,:) = satElevMat;
    newChannelState.HistFiltBs  = histBs;
    newChannelState.HistFiltSat = histSat;
    newChannelState.HistElev    = histElev;
    newChannelState.HistStep    = histStep;
end
% Γεωμετρία των υποψηφίων, για την καταγραφή των handovers.
newChannelState.SatElev_deg     = satElevMat;
newChannelState.BsDist_m        = cellRange3DMat;

end

function [chosenIdx, st, ev] = mobilityStep(candNode, candSinr, candSinrMeas, keepMask, st, P, gateCtx, candOffsetDb, candRlm)
% Ένα βήμα κινητικότητας (χρήστης, MN ή SN): RLF (TS 38.331 §5.3.10), A3
% (§5.5.4.4), αποτυχία HO (TR 36.839 Ορ. 3), επανεγκατάσταση (§5.3.7), ML.
% candSinr: πραγματικό SINR· candSinrMeas: φιλτραρισμένο (A3).
% candOffsetDb: Ocn κάθε υποψηφίου (MLB)· χωρίς όρισμα 0.
% candRlm: SINR των παραθύρων RLM (.Out 200 ms, .In 100 ms, TR 36.839 §5.2.1.3)·
% χωρίς όρισμα το SINR του βήματος.
if nargin < 8 || isempty(candOffsetDb)
    candOffsetDb = zeros(size(candSinrMeas));
end
if nargin < 9 || isempty(candRlm)
    candRlm = struct('Out', candSinr, 'In', candSinr);
end
ev = struct('Cause', "", 'Rlf', false, 'HoFail', false, 'Early', false, 'GateFeat', [], ...
    'Target', "", 'Probe', "");
valid = keepMask & isfinite(candSinrMeas);
pN = st.Node;

if pN == "" || pN == "None"
    [chosenIdx, st] = cellSelection(candNode, candSinr, candSinrMeas, valid, P, st);
    return;
end

iPrev = find(candNode == pN & valid, 1);
if isempty(iPrev)
    iPrev = 0;
    sOut = -Inf;  sIn = -Inf;   % η ζεύξη δεν μετριέται: out-of-sync
else
    sOut = candRlm.Out(iPrev);  % μέσος όρος 200 ms
    sIn  = candRlm.In(iPrev);   % μέσος όρος 100 ms
end

% ---- RLM ----
if st.T310 < 0
    if sOut < P.QoutDb
        st.Oos = st.Oos + 1;
    else
        st.Oos = 0;
    end
    if st.Oos >= P.N310
        st.T310 = 0; st.Oos = 0; st.Is = 0;
    end
else
    st.T310 = st.T310 + 1;
    if sIn > P.QinDb
        st.Is = st.Is + 1;
    else
        st.Is = 0;
    end
    if st.Is >= P.N311
        st.T310 = -1; st.Is = 0;
        st.Wait = 0;   % πίσω στην κατάσταση 1 (TR 36.839 §5.4.1)
    elseif st.T310 >= P.NT310
        ev.Rlf = true;
        ev.HoFail = st.Count > 0;    % RLF στην κατάσταση 2
        ev.Cause = "RLF";
        [chosenIdx, st] = cellSelection(candNode, candSinr, candSinrMeas, valid, P, st);
        return;
    end
end

% ---- A3 ----
chosenIdx = iPrev;
if st.Wait > 0
    % Μετά από αποτυχία HO με τον T310 να τρέχει: ο χρήστης μένει στον κόμβο ως
    % τη λήξη του T310 (RLF) ή την επιστροφή στην κατάσταση 1 (TR 36.839 §5.4.1).
    st.Pending = ""; st.Count = 0;
    return;
end
masked = candSinrMeas + candOffsetDb;   % Mn + Ocn (TS 38.331 §5.5.4.4)
masked(~valid) = -Inf;
if iPrev > 0
    masked(iPrev) = candSinrMeas(iPrev);
    mServ = candSinrMeas(iPrev);
else
    mServ = -Inf;
end
[mBest, iBest] = max(masked);
if ~isfinite(mBest) || iBest == iPrev
    st.Pending = ""; st.Count = 0; st.Wait = 0;
    return;
end
if mBest - P.HysDb > mServ
    if st.Pending == candNode(iBest)
        st.Count = st.Count + 1;
    else
        st.Pending = candNode(iBest);
        st.Count = 1;
    end
else
    st.Pending = ""; st.Count = 0; st.Wait = 0;   % η συνθήκη έπαψε να ισχύει
    return;
end
if st.Count < P.NTtt
    % ---- Κατάσταση 2: σημείο απόφασης (είσοδος A3, μετά ανά reportInterval) ----
    if mod(st.Count - 1, P.NReport) ~= 0
        return;
    end
    ev.Probe = candNode(iBest);
    if isempty(gateCtx)
        return;
    end
    % Με ML: αν προβλέπεται αποτυχία με αναμονή του TTT, εντολή HO τώρα.
    [early, ev.GateFeat] = mlGateDecision(gateCtx, candNode, iBest, pN);
    if ~early
        return;
    end
    ev.Early = true;
end

% ---- Εντολή handover ----
ev.Target = candNode(iBest);
st.Pending = ""; st.Count = 0; st.Wait = 0;
if st.T310 >= 0
    ev.HoFail = true;   % κριτήριο 1: ο T310 τρέχει, ο χρήστης μένει
    st.Wait = 1;        % ως τη λήξη ή τη διακοπή του T310 (TR 36.839 §5.4.1)
    return;
end
if candRlm.Out(iBest) < P.QoutDb
    % κατάσταση 3: ο στόχος δεν είναι προσβάσιμος (μέσος όρος όπως για τον T310)
    ev.HoFail = true;
    ev.Cause = "HOF";
    [chosenIdx, st] = cellSelection(candNode, candSinr, candSinrMeas, valid, P, st);
    return;
end
ev.Cause = "HO";
chosenIdx = iBest;
st.Node = candNode(iBest);
st.Oos = 0; st.Is = 0; st.T310 = -1;   % νέα ζεύξη, νέα παρακολούθηση
end

function [chosenIdx, st] = cellSelection(candNode, candSinr, candSinrMeas, valid, P, st)
% Επιλογή κελιού: ο καλύτερος με SINR >= MCS 0, αλλιώς outage.
usable = valid & (candSinr >= P.MinUsableDb);
st.Pending = ""; st.Count = 0; st.Wait = 0; st.Oos = 0; st.Is = 0; st.T310 = -1;
if ~any(usable)
    chosenIdx = 0;
    st.Node = "None";
    return;
end
m = candSinrMeas;
m(~usable) = -Inf;
[~, chosenIdx] = max(m);
st.Node = candNode(chosenIdx);
end

function [early, feat] = mlGateDecision(g, candNode, iBest, servNode)
% Απόφαση σταθμού στην κατάσταση 2: P(αποτυχία HO αν περιμένει το TTT) από το
% μοντέλο (TR 36.839 Ορ. 3)· εντολή HO τώρα αν > κατώφλι.
tgtNode = candNode(iBest);
[satF, idxF] = gateNodeIndex(servNode);
[satT, idxT] = gateNodeIndex(tgtNode);
mF = [gateMeas(g, satF, idxF, 0), gateMeas(g, satF, idxF, g.Lag), gateMeas(g, satF, idxF, 2*g.Lag)];
mT = [gateMeas(g, satT, idxT, 0), gateMeas(g, satT, idxT, g.Lag), gateMeas(g, satT, idxT, 2*g.Lag)];
feat = handoverFeatures(struct('SinrFrom', mF, 'SinrTo', mT, ...
    'LagS', g.Lag*g.DtS, 'NumUsers', g.NumUsers, ...
    'ReturnToPrev', tgtNode == g.Prev, 'StayFrom_s', (g.Stay + 1)*g.DtS, ...
    'ElevFrom', gateGeom(g.Elev, satF, idxF), 'ElevTo', gateGeom(g.Elev, satT, idxT), ...
    'DistFrom', gateGeom(g.Dist, ~satF, idxF), 'DistTo', gateGeom(g.Dist, ~satT, idxT), ...
    'LoadFrom', sum(g.LoadRho(g.LoadNode == servNode)), ...
    'LoadTo', sum(g.LoadRho(g.LoadNode == tgtNode)), ...
    'UsersOnFrom', sum(g.PrevNodes == servNode), 'UsersOnTo', sum(g.PrevNodes == tgtNode)));
x = [feat, satF, satT];
% Ακολουθία των 2 s πριν από την απόφαση, παλαιότερο -> τρέχον βήμα.
seq = nan(g.W, 4);
for k = 1:g.W
    lag = g.W - k;
    seq(k,:) = [gateMeas(g, satF, idxF, lag), gateMeas(g, satT, idxT, lag), ...
                gateElev(g, satF, idxF, lag), gateElev(g, satT, idxT, lag)];
end
feat = [feat, reshape(seq, 1, [])];
p = handoverLstmPredict(g.Gate.Model, seq, x(g.Gate.StatIdx));
early = p > g.Gate.Threshold;
end

function v = gateElev(g, isSat, idx, lag)
% Ανύψωση δορυφόρου lag βήματα πριν· NaN για σταθμό βάσης ή εκτός ιστορικού.
v = NaN;
if ~isSat || lag >= g.W || g.Step - lag < 1
    return;
end
if lag == 0
    v = g.Elev(idx);
else
    v = g.HistElev(mod(g.Step - lag - 1, g.W) + 1, g.User, idx);
end
end

function v = gateMeas(g, isSat, idx, lag)
% Φιλτραρισμένη μέτρηση lag βήματα πριν· NaN εκτός ιστορικού.
v = NaN;
if lag >= g.W || g.Step - lag < 1
    return;
end
if lag == 0
    if isSat, v = g.FiltSat(idx); else, v = g.FiltBs(idx); end
    return;
end
slot = mod(g.Step - lag - 1, g.W) + 1;
if isSat
    v = g.HistSat(slot, g.User, idx);
else
    v = g.HistBs(slot, g.User, idx);
end
end

function v = gateGeom(row, applies, idx)
% Ανύψωση (δορυφόρος) ή απόσταση (σταθμός) του κόμβου· NaN για τον άλλο τύπο.
if applies
    v = row(idx);
else
    v = NaN;
end
end

function [isSat, idx] = gateNodeIndex(node)
isSat = startsWith(node, "SAT-");
if isSat
    idx = str2double(extractAfter(node, "SAT-"));
else
    idx = str2double(extractAfter(node, "BS"));
end
end

function [capacityMbpsVec, throughputMbpsVec, serviceStateVec, ...
          nodePowerWattsVec, energyPerBitUJVec, networkEnergy, deliveredBits, ...
          useNode, useVal] = ...
          allocateAndTally(nodeVec, typeVec, sinrDbVec, simParameters, satParameters, alloc, ...
          snNodeVec, snTypeVec, snSinrDbVec, bufBits, dtS)
% Εύρος, χωρητικότητα, ισχύς και ενέργεια/bit για δεδομένη ανάθεση.
% Με SN (MR-DC, split bearer, TS 37.340 §4.2.2): ο ρυθμός του χρήστη είναι το
% άθροισμα των ζεύξεων MN και SN· κάθε ζεύξη παίρνει ίσο μερίδιο του κόμβου της.
% bufBits: bits στην ουρά κάθε χρήστη (Inf = full buffer). Το εύρος μοιράζεται
% στους χρήστες με δεδομένα· ο χρήστης χωρίς δεδομένα έχει χωρητικότητα όσο θα
% έπαιρνε αν ερχόταν πακέτο. deliveredBits: bits του βήματος (dtS)·
% useNode/useVal: χρήση PRB ανά κόμβο στο βήμα (TS 38.314 §4.2.1.6).
numUsers = numel(nodeVec);
numBs    = alloc.numBs;
if nargin < 7 || isempty(snNodeVec)
    snNodeVec   = strings(numUsers,1);
    snTypeVec   = strings(numUsers,1);
    snSinrDbVec = nan(numUsers,1);
end
if nargin < 10 || isempty(bufBits)
    bufBits = inf(numUsers,1);
    dtS = 1;
end

capacityMbpsVec   = nan(numUsers,1);
throughputMbpsVec = zeros(numUsers,1);
serviceStateVec   = repmat("Outage", numUsers, 1);
nodePowerWattsVec = nan(numUsers,1);
energyPerBitUJVec = inf(numUsers,1);

conn  = typeVec ~= "Outage";
hasSn = conn & snNodeVec ~= "" & snNodeVec ~= "None";
linkUser = [find(conn); find(hasSn)];
linkNode = [nodeVec(conn); snNodeVec(hasSn)];
linkType = [typeVec(conn); snTypeVec(hasSn)];
linkSinr = [sinrDbVec(conn); snSinrDbVec(hasSn)];
linkIsMn = [true(sum(conn),1); false(sum(hasSn),1)];
nL = numel(linkNode);

% Πλήθος ζεύξεων με δεδομένα ανά κόμβο (ίσος διαμοιρασμός εύρους)· η ζεύξη
% χρήστη χωρίς δεδομένα μετράει μόνο για τη δική της χωρητικότητα.
active     = conn & bufBits > 0;
linkActive = active(linkUser);
[useNode, ~, grp] = unique(linkNode);
grp = grp(:);
nodeActive = accumarray(grp, double(linkActive), [numel(useNode) 1]);
linkLoad   = nodeActive(grp) + ~linkActive;

bsPowerW  = simParameters.Power.NumTrx * ...
    (simParameters.Power.P0 + simParameters.Power.DeltaP * alloc.pOutPerChainW);
pOutSatW  = 10^((satParameters.TxPower - 30)/10);
satPowerW = satParameters.Power.Pfix + pOutSatW / satParameters.Power.EtaPA;

capUser = zeros(numUsers,1);
bwUser  = zeros(numUsers,1);
pwUser  = zeros(numUsers,1);
for l = 1:nL
    % Ισχύς: EARTH για BS, γραμμικός ενισχυτής για δορυφόρο.
    if linkType(l) == "Terrestrial"
        nodeBW = alloc.BW_bs;     nodePowerW = bsPowerW;
    else
        nodeBW = satParameters.Bandwidth; nodePowerW = satPowerW;
    end
    % Shannon με όριο το MCS 27 (256QAM)· κάτω από MCS 0 (ή χωρίς μέτρηση) ρυθμός 0.
    if linkSinr(l) >= alloc.minUsableDb
        se = min(log2(1 + 10^(linkSinr(l)/10)), alloc.maxSe);
    else
        se = 0;
    end
    u = linkUser(l);
    capUser(u) = capUser(u) + nodeBW / linkLoad(l) * se;   % bits/s
    bwUser(u)  = bwUser(u) + nodeBW;
    pwUser(u)  = pwUser(u) + nodePowerW / linkLoad(l);
    if linkIsMn(l)
        nodePowerWattsVec(u) = nodePowerW;
    end
end

% Χρόνος μετάδοσης στο βήμα και bits που παραδίδονται· χρήστης με δεδομένα
% αλλά χωρίς ρυθμό κρατά το μερίδιό του όλο το βήμα.
busyS = zeros(numUsers,1);
deliveredBits = zeros(numUsers,1);
canTx = active & capUser > 0;
busyS(active) = dtS;
busyS(canTx)  = min(dtS, bufBits(canTx) ./ capUser(canTx));
deliveredBits(canTx) = capUser(canTx) .* busyS(canTx);
% Χρήση PRB του κόμβου: μερίδιο κάθε ζεύξης x κλάσμα του βήματος σε μετάδοση.
useLink = double(linkActive) .* busyS(linkUser) / dtS ./ linkLoad;
useVal  = accumarray(grp, useLink, [numel(useNode) 1]);

for u = find(conn)'
    capacityMbpsVec(u)   = capUser(u) * 1e-6;
    throughputMbpsVec(u) = deliveredBits(u) / dtS * 1e-6;
    % Κατάσταση υπηρεσίας, επί του συνολικού εύρους των κόμβων του χρήστη.
    if capUser(u) / bwUser(u) >= alloc.targetNormalizedSe
        serviceStateVec(u) = "Served";
    else
        serviceStateVec(u) = "BelowTarget";
    end
    % Ενέργεια ανά bit: μερίδια της ισχύος των κόμβων / ρυθμός (µJ/bit).
    energyPerBitUJVec(u) = pwUser(u) / capUser(u) * 1e6;
end

%% ------------------ Ενεργειακή απόδοση δικτύου ------------------
% bit/J: πλήρης κόμβος και μόνο ενισχυτής.
networkEnergy = struct();
totalRateBps      = sum(throughputMbpsVec) * 1e6;   % παραδοθέντα bits
bsFullW           = bsPowerW;
bsRfW             = simParameters.Power.NumTrx * simParameters.Power.DeltaP * alloc.pOutPerChainW;
bsSleepW          = simParameters.Power.NumTrx * simParameters.Power.Psleep;
satFullW          = satPowerW;
satRfW            = pOutSatW / satParameters.Power.EtaPA;

activeBs  = sum(ismember("BS" + string((1:numBs)'), linkNode));
idleBs    = numBs - activeBs;
satActive = numel(unique(linkNode(linkType == "Satellite")));   % δορυφόροι με χρήστες

% Πλήρης: ενεργοί BS κατά EARTH, αδρανείς σε Psleep, δορυφόροι μόνο όταν εξυπηρετούν.
networkEnergy.TotalPower_W    = activeBs*bsFullW + idleBs*bsSleepW + satActive*satFullW;
networkEnergy.TotalPowerRf_W  = activeBs*bsRfW + satActive*satRfW;
networkEnergy.TotalRate_bps   = totalRateBps;
networkEnergy.ActiveBs        = activeBs;
networkEnergy.IdleBs          = idleBs;
networkEnergy.SatActive       = satActive;
networkEnergy.BitPerJoule     = totalRateBps / networkEnergy.TotalPower_W;
networkEnergy.BitPerJouleRf   = totalRateBps / networkEnergy.TotalPowerRf_W;
networkEnergy.ServedUsers     = sum(serviceStateVec == "Served");
networkEnergy.BelowTargetUsers= sum(serviceStateVec == "BelowTarget");
networkEnergy.OutageUsers     = sum(serviceStateVec == "Outage");
networkEnergy.SatelliteUsers  = sum(typeVec == "Satellite");
networkEnergy.MultiConnUsers  = sum(hasSn);
networkEnergy.TargetNormSe    = alloc.targetNormalizedSe;
end

function s = ternaryStr(cond, a, b)
if cond, s = a; else, s = b; end
end

function n = poissonRand(mu, N)
% N τιμές Poisson με μέση τιμή mu (μέθοδος Knuth, για μικρό mu).
n = zeros(N,1);
if mu <= 0
    return;
end
L = exp(-mu);
for i = 1:N
    k = 0;
    p = rand;
    while p > L
        k = k + 1;
        p = p * rand;
    end
    n(i) = k;
end
end

function q = quantizeQOffsetDb(offsetDb)
% Πλησιέστερη τιμή του Q-OffsetRange (TS 38.331), συμμετρικά.
levels = [0:6, 8:2:24];
[~, k] = min(abs(levels - abs(offsetDb(:))), [], 2);
q = reshape(sign(offsetDb(:)) .* levels(k)', size(offsetDb));
end

function [nodes, rho] = virtualLoad(nodeVec, sinrDbVec, targetNormalizedSe, maxSe, minUsableDb)
% Εικονικός φόρτος ρ_c = Σ target/SE_u (Awada et al., PIMRC 2010),
% χωρίς τους χρήστες κάτω από MCS 0.
served = nodeVec ~= "None" & nodeVec ~= "" & isfinite(sinrDbVec) & sinrDbVec >= minUsableDb;
nodes  = unique(nodeVec(served));
rho    = zeros(numel(nodes),1);
se     = min(log2(1 + 10.^(sinrDbVec/10)), maxSe);
for i = 1:numel(nodes)
    onNode = served & nodeVec == nodes(i);
    rho(i) = sum(targetNormalizedSe ./ se(onNode));
end
end

function s = policySummary(capacityMbpsVec, throughputMbpsVec, networkEnergy, numUsers, spectrumMHz, ho, dtS)
% KPIs μιας πολιτικής για ένα βήμα.
served = ~isnan(capacityMbpsVec);
s = struct();
if any(served)
    s.MeanCapacity_Mbps = mean(capacityMbpsVec(served));
else
    s.MeanCapacity_Mbps = NaN;
end
s.TotalRate_Mbps   = sum(throughputMbpsVec);
s.FracServed       = networkEnergy.ServedUsers / numUsers;
s.FracBelowTarget  = networkEnergy.BelowTargetUsers / numUsers;
s.FracOutage       = networkEnergy.OutageUsers / numUsers;
s.FracSatellite    = networkEnergy.SatelliteUsers / numUsers;
s.TotalPower_W     = networkEnergy.TotalPower_W;
s.TotalPowerRf_W   = networkEnergy.TotalPowerRf_W;
s.BitPerJoule      = networkEnergy.BitPerJoule;
s.BitPerJouleRf    = networkEnergy.BitPerJouleRf;
s.Spectrum_MHz     = spectrumMHz;   % διαθέσιμο (όχι χρησιμοποιούμενο) φάσμα
% Ρυθμοί γεγονότων ανά χρήστη ανά λεπτό (TR 36.839 Ορισμοί 2, 3, 5).
perUserMin = 60 / (numUsers * dtS);
s.HoRate_perUserMin         = (ho.TerrTerr + ho.TerrSat + ho.SatSat) * perUserMin;
s.HoRateTerrTerr_perUserMin = ho.TerrTerr * perUserMin;
s.HoRateTerrSat_perUserMin  = ho.TerrSat  * perUserMin;
s.HoRateSatSat_perUserMin   = ho.SatSat   * perUserMin;
s.PingPongRate_perUserMin   = ho.PingPong * perUserMin;
s.RlfRate_perUserMin        = (ho.RlfTerr + ho.RlfSat) * perUserMin;
s.RlfRateTerr_perUserMin    = ho.RlfTerr * perUserMin;
s.RlfRateSat_perUserMin     = ho.RlfSat  * perUserMin;
s.HoFailRate_perUserMin     = ho.HoFail  * perUserMin;
s.HoEarlyRate_perUserMin    = ho.Early   * perUserMin;   % HO νωρίτερα από το μοντέλο (ML)
% Πολυσυνδεσιμότητα (MultiConn*, TS 37.340): χρήστες με SN και διαδικασίες του SN.
s.FracMultiConn             = networkEnergy.MultiConnUsers / numUsers;
s.SnAddRate_perUserMin      = ho.SnAdd     * perUserMin;
s.SnChangeRate_perUserMin   = ho.SnChange  * perUserMin;
s.ScgFailRate_perUserMin    = ho.ScgFail   * perUserMin;
s.SnReleaseRate_perUserMin  = ho.SnRelease * perUserMin;
end

function rho = shadowFadingCorrelation(moveDistance, scenario, isLos)
% Αυτοσυσχέτιση σκίασης exp(-Δd/d_corr) (TR 38.901 εξ. 7.4-5, Πίν. 7.5-6)·
% ανά στοιχείο (moveDistance και isLos πίνακες συμβατών διαστάσεων).
switch scenario
    case 'UMi'
        dCorr = 10*isLos + 13*~isLos;
    otherwise
        dCorr = 37*isLos + 50*~isLos;
end
rho = exp(-moveDistance ./ dCorr);
end

function fadeDb = smallScaleFadingDb(isLos, KdB, nAvg)
% Γρήγορες διαλείψεις σε dB ανά ζεύξη: Rician με παράγοντα K (dB) σε LOS,
% Rayleigh σε NLOS, μέσος όρος nAvg ανεξάρτητων δειγμάτων ισχύος (E[|h|^2] = 1).
% isLos, nAvg: μία τιμή ανά ζεύξη· KdB: βαθμωτό ή μία τιμή ανά ζεύξη (μόνο LOS).
% Επιστρέφει στήλη.
isLos = isLos(:);
nAvg  = nAvg(:);
n = numel(isLos);
if isscalar(KdB)
    KdB = repmat(KdB, n, 1);
else
    KdB = KdB(:);
end
powLin = nan(n, 1);
for m = unique(nAvg)'
    iN = find(~isLos & nAvg == m);
    if ~isempty(iN)
        powLin(iN) = sum(-log(rand(numel(iN), m)), 2) / m;   % |h|^2 ~ Exp(1)
    end
    iL = find(isLos & nAvg == m);
    if ~isempty(iL)
        Klin  = 10.^(KdB(iL)/10);
        s     = sqrt(Klin./(Klin+1));       % πλάτος LOS συνιστώσας
        sigma = sqrt(1./(2*(Klin+1)));      % τυπ. απόκλιση ανά διάσταση scatter
        h     = (s + sigma.*randn(numel(iL), m)) + 1i*(sigma.*randn(numel(iL), m));
        powLin(iL) = sum(abs(h).^2, 2) / m; % s^2 + 2*sigma^2 = 1
    end
end
fadeDb = 10*log10(powLin);
end

function isValid = isValidTerrestrialLink(d2D, hUT, fcHz)
% Πεδίο ισχύος UMa/UMi (TR 38.901 Πίν. 7.4.1-1).
isValid = d2D  >= 10   & d2D  <= 5000 & ...
          hUT  >= 1.5  & hUT  <= 22.5 & ...
          fcHz >= 0.5e9 & fcHz <= 100e9;
end

function z = arLatent(zPrev, moveM, dCorrM)
% Κρυφές N(0,1) με αυτοσυσχέτιση exp(-Δd/d_corr) (TR 38.901 εξ. 7.4-5)·
% χωρίς προηγούμενη τιμή (NaN): ανεξάρτητο δείγμα. zPrev: χρήστες x ζεύξεις,
% moveM: μετακίνηση ανά χρήστη (στήλη).
z   = randn(size(zPrev));
r   = exp(-moveM ./ dCorrM) .* ones(size(zPrev));
has = isfinite(zPrev);
z(has) = r(has).*zPrev(has) + sqrt(1 - r(has).^2).*z(has);
end

function T = ntnChannelTables38811(scenario, fcHz)
% Παράμετροι του καναλιού δορυφόρου-χρήστη, TR 38.811 V15.4.0, S-band, στις
% γωνίες αναφοράς 10°:10°:90°.
%   PLos                     Πίν. 6.6.1-1
%   SfLosDb/SfNlosDb/ClNlosDb Πίν. 6.6.2-1 (Dense Urban), 6.6.2-2 (Urban),
%                            6.6.2-3 (Suburban, Rural)
%   KMuDb/KSdDb (LOS), αποστάσεις συσχέτισης SF και K: Πίν. 6.7.2-1a..8a
%   DcorrLosM: κατάσταση LOS (το TR 38.811 δεν την ορίζει)· d_LOS του
%   αντίστοιχου σεναρίου του TR 38.901 (Πίν. 7.6.3.1-2): UMa 50 m, RMa 60 m.
if fcHz >= 6e9
    error('ntnChannelTables38811:Band', ...
        'Only the S-band tables of TR 38.811 are implemented (carrier %.2f GHz).', fcHz/1e9);
end
T = struct('Scenario', string(scenario), 'ElevRefDeg', 10:10:90);
clDenseUrbanUrban = [34.3 30.9 29.0 27.7 26.8 26.2 25.8 25.5 25.5];
switch string(scenario)
    case "DenseUrban"
        T.PLos     = [28.2 33.1 39.8 46.8 53.7 61.2 73.8 82.0 98.1] / 100;
        T.SfLosDb  = [3.5 3.4 2.9 3.0 3.1 2.7 2.5 2.3 1.2];
        T.SfNlosDb = [15.5 13.9 12.4 11.7 10.6 10.5 10.1 9.2 9.2];
        T.ClNlosDb = clDenseUrbanUrban;
        T.KMuDb    = [4.4 9.0 9.3 7.9 7.4 7.0 6.9 6.5 6.8];
        T.KSdDb    = [3.3 6.6 6.1 4.0 3.0 2.6 2.2 2.1 1.9];
        T.DcorrSfLosM = 37; T.DcorrSfNlosM = 50; T.DcorrKM = 12; T.DcorrLosM = 50;
    case "Urban"
        T.PLos     = [24.6 38.6 49.3 61.3 72.6 80.5 91.9 96.8 99.2] / 100;
        T.SfLosDb  = 4*ones(1,9);
        T.SfNlosDb = 6*ones(1,9);
        T.ClNlosDb = clDenseUrbanUrban;
        T.KMuDb    = [31.83 18.78 10.49 7.46 6.52 5.47 4.54 4.03 3.68];
        T.KSdDb    = [13.84 13.78 10.42 8.01 8.27 7.26 5.53 4.49 3.14];
        T.DcorrSfLosM = 37; T.DcorrSfNlosM = 50; T.DcorrKM = 12; T.DcorrLosM = 50;
    case {"Suburban", "Rural"}
        T.PLos     = [78.2 86.9 91.9 92.9 93.5 94.0 94.9 95.2 99.8] / 100;
        T.SfLosDb  = [1.79 1.14 1.14 0.92 1.42 1.56 0.85 0.72 0.72];
        T.SfNlosDb = [8.93 9.08 8.78 10.25 10.56 10.74 10.17 11.52 11.52];
        T.ClNlosDb = [19.52 18.17 18.42 18.28 18.63 17.68 16.50 16.30 16.30];
        if string(scenario) == "Suburban"
            T.KMuDb = [11.40 19.45 20.80 21.20 21.60 19.75 12.00 12.85 12.85];
            T.KSdDb = [6.26 10.32 16.34 15.63 14.22 14.19 5.70 9.91 9.91];
            T.DcorrSfLosM = 37; T.DcorrSfNlosM = 50; T.DcorrKM = 12; T.DcorrLosM = 50;
        else
            T.KMuDb = [24.72 12.31 8.05 6.21 5.04 4.42 3.92 3.65 3.59];
            T.KSdDb = [5.07 5.75 5.46 5.23 3.95 3.75 2.56 1.77 1.77];
            T.DcorrSfLosM = 37; T.DcorrSfNlosM = 120; T.DcorrKM = 40; T.DcorrLosM = 60;
        end
    otherwise
        error('ntnChannelTables38811:Scenario', ...
            'Unknown NTN scenario "%s"; valid: "DenseUrban", "Urban", "Suburban", "Rural".', scenario);
end
end

function [plDb, isLos] = ntnLinkLoss38811(T, elevDeg, fsplGasDb, zLos, zSfLos, zSfNlos, zK, ...
    nAvg, useSoftLos, softLosK)
% Απώλειες ζεύξης δορυφόρου-χρήστη (dB), TR 38.811:
%   PL = FSPL + αέρια + SF + CL                    (εξ. 6.6-1, 6.6-4)
%   SF ~ N(0, σ_SF²) ανά κατάσταση· CL = 0 σε LOS   (§6.6.2)
%   LOS με πιθανότητα P_LOS                         (§6.6.1)
%   γρήγορες διαλείψεις: Rician με K ~ N(μ_K, σ_K) dB σε LOS, Rayleigh σε NLOS
%   (§6.7.2), μέσος όρος nAvg δειγμάτων.
% Τιμές της πλησιέστερης γωνίας αναφοράς (§6.6.1, §6.6.2).
% Κρυφές μεταβλητές z ~ N(0,1): η κατάσταση LOS όπως στο επίγειο σκέλος.
% Όλα τα ορίσματα ανά ζεύξη (στήλες, ίδιο πλήθος)· επιστρέφει στήλες.
col = @(v) reshape(v, [], 1);
i = min(max(round(col(elevDeg)/10), 1), numel(T.ElevRefDeg));
n = numel(i);
pLos  = col(T.PLos(i));
isLos = 0.5*erfc(-col(zLos)/sqrt(2)) < pLos;
kDb   = col(T.KMuDb(i)) + col(T.KSdDb(i)).*col(zK);
plL = col(fsplGasDb) + col(T.SfLosDb(i)).*col(zSfLos) - smallScaleFadingDb(true(n,1), kDb, nAvg);
plN = col(fsplGasDb) + col(T.ClNlosDb(i)) + col(T.SfNlosDb(i)).*col(zSfNlos) ...
    - smallScaleFadingDb(false(n,1), 0, nAvg);
if useSoftLos
    % Soft LOS (TR 38.901 §7.6.3.3, εξ. 7.6-18/19), όπως στο επίγειο σκέλος.
    losSoft = 0.5 + atan(softLosK*(-col(zLos) + sqrt(2)*erfinv(2*pLos - 1)))/pi;
    plDb = -10*log10(losSoft.*10.^(-plL/10) + (1 - losSoft).*10.^(-plN/10));
else
    plDb = plN;
    plDb(isLos) = plL(isLos);
end
end

function [b0, m, omega] = shadowedRicianElevParams(elevDeg)
% Παράμετροι Shadowed Rician από την ανύψωση (Abdi et al. 2003, εξ. 19), 20°-80°.
th = elevDeg;
b0    = -4.7943e-8*th^3 + 5.5784e-6*th^2 - 2.1344e-4*th + 3.2710e-2;
m     =  6.3739e-5*th^3 + 5.8533e-4*th^2 - 1.5973e-1*th + 3.5156;
omega =  1.4428e-5*th^3 - 2.3798e-3*th^2 + 1.2702e-1*th - 1.4864;
end

function [b0, m, omega] = shadowedRicianStateParams(state)
% Σταθερές καταστάσεις σκίασης (Abdi et al. 2003, Πίν. III) - ανάλυση ευαισθησίας.
switch lower(string(state))
    case "light"
        b0 = 0.158; m = 19.4;  omega = 1.29;
    case "average"
        b0 = 0.126; m = 10.1;  omega = 0.835;
    case "heavy"
        b0 = 0.063; m = 0.739; omega = 8.97e-4;
    otherwise
        error('shadowedRicianStateParams:UnknownState', ...
            'Unknown shadowing state "%s"; valid: "light", "average", "heavy".', state);
end
end

function fadeDb = shadowedRicianFadingDb(b0, m, omega, nAvg, uShadow)
% Shadowed Rician σε dB (Abdi et al. 2003, εξ. 1)· σκίαση σταθερή στο βήμα.
if nargin < 4 || isempty(nAvg)
    nAvg = 1;
end
% Z^2 ~ Gamma(m, omega/m): από το εκατοστημόριο uShadow, αλλιώς ανεξάρτητο δείγμα.
if nargin >= 5 && ~isempty(uShadow)
    uShadow = min(max(uShadow, eps), 1 - eps);
    losAmp  = sqrt((omega/m) * gammaincinv(uShadow, m));   % |Z|, E[Z^2] = omega
else
    losAmp  = sqrt(gammaRand(m, omega/m));
end
scatter = sqrt(b0)*(randn(1,nAvg) + 1i*randn(1,nAvg));   % E[|A|^2] = 2*b0
if nAvg == 1
    fadeDb = 20*log10(abs(losAmp + scatter));
else
    fadeDb = 10*log10(mean(abs(losAmp + scatter).^2));
end
end

function f = l3Filter(mNow, fPrev, alpha)
% Φίλτρο L3 (TS 38.331 §5.5.3.2): F_n = (1 - a)*F_{n-1} + a*M_n, σε dB· F_0 = M_1.
% Ανά στοιχείο (mNow, fPrev ίδιων διαστάσεων).
f   = mNow;
has = isfinite(fPrev);
f(has) = (1 - alpha)*fPrev(has) + alpha*mNow(has);
end

function w = rlmWindowDb(hist, cur, n)
% SINR του παραθύρου RLM (TR 36.839 §5.2.1.3): μέσος όρος σε dB των n τελευταίων
% βημάτων, μαζί με το τρέχον (cur, στήλη). hist: [παλαιότερο ... πιο πρόσφατο] x
% υποψήφιοι· τα βήματα χωρίς τιμή παραλείπονται. Χωρίς τρέχουσα τιμή: cur.
w = cur;
if n <= 1 || isempty(hist)
    return;
end
past = hist(end-n+2:end, :);
past(~isfinite(past)) = NaN;
ok = isfinite(cur);
w(ok) = mean([past(:, ok); cur(ok)'], 1, 'omitnan')';
end

function v = measParam(p, name, dflt)
% Ανάγνωση πεδίου από το προαιρετικό υπο-struct Meas, με προεπιλογή.
v = dflt;
if isfield(p, 'Meas') && isfield(p.Meas, name) && ~isempty(p.Meas.(name))
    v = p.Meas.(name);
end
end

function x = gammaRand(shape, scale)
% Δείγμα Gamma (Marsaglia & Tsang 2000), χωρίς Statistics Toolbox.
if shape < 1
    x = gammaRand(shape + 1, scale) * rand()^(1/shape);
    return;
end
d = shape - 1/3;
c = 1/sqrt(9*d);
while true
    v = -1;
    while v <= 0
        z = randn();
        v = (1 + c*z)^3;
    end
    u = rand();
    if log(u) < 0.5*z^2 + d - d*v + d*log(v)
        x = d*v*scale;
        return;
    end
end
end

function pLos = losProbability38901(d2D, hUT, scenario)
% Πιθανότητα LOS ζεύξης BS-χρήστη (TR 38.901 Πίν. 7.4.2-1).
pLos = ones(size(d2D));
far  = d2D > 18;
d    = d2D(far);
switch scenario
    case 'UMi'
        pLos(far) = 18./d + exp(-d/36) .* (1 - 18./d);
    case 'UMa'
        h = hUT(far);
        Cprime = zeros(size(d));
        hi = h > 13;
        g = 1.25e-6 * d(hi).^3 .* exp(-d(hi)/150);
        Cprime(hi) = ((h(hi) - 13)/10).^1.5 .* g;
        pLos(far) = (18./d + exp(-d/63) .* (1 - 18./d)) .* (1 + Cprime);
    otherwise
        error('losProbability38901:UnsupportedScenario', ...
            'Unsupported PathLoss.Scenario "%s"; the LOS probability (TR 38.901 §7.4.2) is implemented for "UMa" and "UMi" only.', ...
            scenario);
end
end

function pla_dB = gasAttenuationSlantP676(freqHz, elevDeg)
% Απόσβεση αερίων (TR 38.811 εξ. 6.6-8· ITU-R P.676, P.835).
persistent cacheFreqHz cacheAzenith
if ~isempty(cacheFreqHz) && cacheFreqHz == freqHz
    pla_dB = cacheAzenith ./ sind(elevDeg);
    return;
end
TcRef    = 15;        % °C (= 288.15 K)
TKRef    = 288.15;    % K
pPaRef   = 101325;    % Pa
pHpaRef  = 1013.25;   % hPa
rhoRef   = 7.5;       % g/m^3 (υδρατμοί)

freqGHz = freqHz / 1e9;

gammaDry = gaspl(1000, freqHz, TcRef, pPaRef, 0);       % dB/km, μόνο O2
gammaTot = gaspl(1000, freqHz, TcRef, pPaRef, rhoRef);  % dB/km, O2 + υδρατμοί
gammaWet = gammaTot - gammaDry;

[ho, hw] = equivalentHeightsP676(freqGHz, TKRef, pHpaRef, rhoRef);

Azenith = gammaDry*ho + gammaWet*hw;   % dB
cacheFreqHz  = freqHz;
cacheAzenith = Azenith;
pla_dB  = Azenith ./ sind(elevDeg);    % dB
end

function [ho, hw] = equivalentHeightsP676(freqGHz, T_K, p_hPa, rho)
% Ισοδύναμα ύψη O2/υδρατμών, ITU-R P.676-12 Annex 2 εξ. (30)-(38).
e_hPa = rho * T_K / 216.7;
rp = (p_hPa + e_hPa) / 1013.25;

% -- Οξυγόνο --
A_o = 0.7832 + 0.00709*(T_K - 273.15);

t1 = (5.1040 / (1 + 0.066*rp^(-2.3))) * ...
     exp(-((freqGHz - 59.7) / (2.87 + 12.4*exp(-7.9*rp)))^2);

fi3 = [118.750334 368.498246 424.763020 487.249273 715.392902 773.839490 834.145546];
ci3 = [0.1597 0.1066 0.1325 0.1242 0.0938 0.1448 0.1374];
t2 = sum( (ci3 * exp(2.12*rp)) ./ ((freqGHz - fi3).^2 + 0.025*exp(2.2*rp)) );

t3 = (0.0114*freqGHz * (15.02*freqGHz^2 - 1353*freqGHz + 5.333e4)) / ...
     ((1 + 0.14*rp^(-2.6)) * (freqGHz^3 - 151.3*freqGHz^2 + 9629*freqGHz - 6803));

ho = (6.1*A_o / (1 + 0.17*rp^(-1.1))) * (1 + t1 + t2 + t3);
if freqGHz >= 70
    ho = min(ho, 10.7*rp^0.3);
end

% -- Υδρατμοί --
A_w = 1.9298 - 0.04166*(T_K - 273.15) + 0.0517*e_hPa;
B_w = 1.1674 - 0.00622*(T_K - 273.15) + 0.0063*e_hPa;
sigma_w = 1 + 1.013 / (1 + exp(-8.6*(rp - 0.57)));

fi4 = [22.235080 183.310087 325.152888 380.197353 439.150807 448.001085 ...
       474.689092 488.490108 556.935985 620.700870 752.033113 916.171582 ...
       970.315022 987.926764];
ai4 = [1.52 7.62 1.56 4.15 0.20 1.63 0.76 0.26 7.81 1.25 16.2 1.47 1.36 1.60];
bi4 = [2.56 10.2 2.70 5.70 0.91 2.46 2.22 2.49 10.0 2.35 20.0 2.58 2.44 1.86];

hw = A_w + B_w * sum( (ai4*sigma_w) ./ ((freqGHz - fi4).^2 + bi4) );
end
