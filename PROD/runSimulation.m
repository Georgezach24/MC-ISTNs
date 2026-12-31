function [chunkTable, summary] = runSimulation(opts)
%RUNSIMULATION Προσομοίωση ISTN (επίγειο UMa + LEO).
%   Μία συνεχής εκτέλεση simDurationS με numUsers χρήστες που κινούνται χωρίς
%   διακοπή (5801 s = μία περίοδος τροχιάς στα 600 km· 570 UE = 10 ανά κελί,
%   M.2412-0 §8.4 Πίν. 5). Αποτελέσματα:
%   μέσος όρος σε όλη την εκτέλεση. Βήμα 0.2 s. Μία διαμόρφωση: πολυσυνδεσιμότητα
%   MR-DC (TS 37.340), με απόφαση ML όταν υπάρχει μοντέλο.
%   Χρήστες 3 km/h, τυχαία κατεύθυνση (M.2412-0 §8.4), wrap-around (TR 38.901).
%   Δορυφόροι: αστερισμός αναφοράς Walker-Delta (TR 38.821 §6.1.4.2 Option-1).
%
%   runSimulation()                              % προεπιλογές
%   runSimulation(struct('simDurationS',900))    % σύντομη δοκιμή
%
% Έξοδοι: Dataset/dataset.csv, Dataset/handover_events.mat,
%         Results/simulation_results.mat, Results/*.png

%% ------------------ Επιλογές ------------------
if nargin < 1 || isempty(opts)
    opts = struct();
end
thisDir = fileparts(mfilename('fullpath'));
def = struct( ...
    'dtSeconds',    0.1, ...    % s, <= 1 m/βήμα στα 30 km/h (M.2412-0 Annex 1 §5.3.2)· L3 κλιμακωμένο στα 200 ms (TR 36.839 §5.2.4)
    'ueSpeedKmh',   [3 30], ... % km/h ανά κατηγορία: πεζοί, σε αυτοκίνητο (TR 38.913 §6.1.4· M.2412 Πίν. 5)
    'ueSpeedShare', [0.8 0.2], ... % μερίδιο χρηστών ανά κατηγορία (TR 38.913 §6.1.4: 80% / 20%)
    'simDurationS', 5801, ...   % s, μία συνεχής εκτέλεση = μία περίοδος τροχιάς του αστερισμού (600 km)
    'numUsers',     570, ...    % χρήστες: 10 ανά κελί (M.2412-0 §8.4 Πίν. 5: 10 UEs per TRxP) x 57 κελιά
    'walkerT',      108, ...    % Walker-Delta i:T/P/F (TR 38.821 §6.1.4.2 Option-1): πλήθος δορυφόρων
    'walkerP',      9, ...      %   τροχιακά επίπεδα
    'walkerF',      2, ...      %   phasing· το μικρότερο T με δορυφόρο >= 20° σε όλη την περιοχή
    'chunkS',       900, ...    % s, σημείο ελέγχου και εγγραφή του dataset (δεν αλλάζει τα αποτελέσματα)
    'datasetStride', 50, ...    % κάθε πόσα βήματα γράφεται γραμμή στο dataset (50 x 0.1 s = 5 s)
    'hysteresisDb',  3, ...      % TS 38.331 §6.3.2: 0..15 dB, βήμα 0.5 dB (τιμή πεδίου 6)
    'timeToTriggerMs', 480, ...  % TR 36.839 Πίν. 5.3.2.1 Set 1 (με offset 3 dB, K = 4)· 5 βήματα στο Δt = 0.1 s
    'pingPongMtsS',  1, ...      % s, ελάχιστος χρόνος παραμονής (MTS) για τον ορισμό του ping-pong
    'rlfQoutDb',    -8, ...      % dB, κατώφλι out-of-sync (TR 36.839 Πίν. 5.2.1.3.1)
    'rlfQinDb',     -6, ...      % dB, κατώφλι in-sync (TR 36.839 Πίν. 5.2.1.3.1)
    'rlfT310Ms',  1000, ...      % ms, T310 (TR 36.839 Πίν. 5.2.1.3.1, προεπιλογή του 36.331)
    'rlfN310',       1, ...      % διαδοχικά out-of-sync που ξεκινούν τον T310 (TR 36.839)
    'rlfN311',       1, ...      % διαδοχικά in-sync που τον σταματούν (TR 36.839)
    'softLosState',  true, ...   % soft LOS (TR 38.901 §7.6.3.3, εξ. 7.6-18/19)· false = σκληρή μετάβαση
    'l3FilterK',     4, ...      % TS 38.331 §6.3.2 filterCoefficient (DEFAULT fc4)· 0 = χωρίς φίλτρο
    'measPeriodMs',  200, ...    % TS 38.133 Πίν. 9.2.5.2-1, FR1 χωρίς DRX
    'measAveraging', true, ...   % μέση τιμή μέτρησης μέσα στο βήμα· false = στιγμιαίο δείγμα
    'bsRings',       2, ...      % δακτύλιοι εξαγωνικού πλέγματος: 2 -> 19 σταθμοί (TR 38.901 Πίν. 7.2-1)
    'bsIsdM',        500, ...    % m, απόσταση σταθμών (TR 38.901 Πίν. 7.8-1, UMa)
    'satFreqReuse',  1, ...      % TR 38.821 Πίν. 6.1.1.1-5: Option 1 = 1, Option 2 = 3
    'satChannelModel', "38.811", ...% κανάλι δορυφόρου: "38.811" (TR 38.811 §6.6-6.7) ή "ShadowedRician" (Abdi et al. 2003)
    'ntnScenario',   "Urban", ...% σενάριο του TR 38.811 (Πίν. 6.6.1-1, 6.6.2-2): Urban, όπως το επίγειο UMa
    'loadReportPeriodMs', 1000, ...% ms, Reporting Periodicity της αναφοράς φόρτου (TS 38.423 §9.1.3.18)
    'mlbMaxOffsetDb', 6, ...     % dB, MLB στο A3 του MN (TS 38.300 §15.5.1): HMmax - f(0) του Nasri & Altman (arXiv:1307.1212)
    'snAddLoadThreshold', 0.9, ...% φόρτος έως τον οποίο ο SN δέχεται προσθήκη (TS 37.340 §10.2· Majamaa et al., WiMob 2022)
    'trafficModel',  "FTP3", ... % FTP model 3 (TR 38.802 Πίν. A.2.1-1· TR 38.821 Πίν. 6.1.1.1-7)· "FullBuffer" = full buffer
    'ftpPacketMbytes', 0.5, ...  % Mbytes ανά πακέτο (TR 38.821 Πίν. 6.1.1.1-7· TR 38.802 Πίν. A.2.1-1)
    'ftpLambdaPerS', 0.65, ...   % 1/s ανά χρήστη, επιλεγμένο ώστε η χρήση πόρων των κελιών να είναι 50% (TR 38.802: 25/50/80%· TR 38.821: 20%, 50/60%)· 300 s (256QAM, 80/20% ταχύτητες, Δt 0.1 s): 50.2%
    'mlGatePath', fullfile(thisDir, '..', 'Model', 'results_handover_lstm', 'handover_lstm.mat'), ... % μοντέλο ML (LSTM)· χωρίς αρχείο = χωρίς ML
    'mlReportIntervalMs', 240, ...% ms, reportInterval (TS 38.331 ReportConfigNR)
    'wrapAround',    true, ...   % wrap-around του πλέγματος (TR 38.901)· απαραίτητο στη συνεχή εκτέλεση
    'bsSectors',     3, ...      % τομείς ανά site: 3 (TR 38.901 Πίν. 7.8-1) ή 1
    'resume',       true, ...   % συνέχιση από σημείο ελέγχου, αν υπάρχει
    'rngSeed',      42, ...
    'datasetPath',  fullfile(thisDir, '..', 'Dataset', 'dataset.csv'), ...
    'handoverEventsPath', fullfile(thisDir, '..', 'Dataset', 'handover_events.mat'), ...
    'outputDir',    fullfile(thisDir, '..', 'Results'), ...
    'label',        '');
fn = fieldnames(def);
for k = 1:numel(fn)
    if ~isfield(opts, fn{k}) || isempty(opts.(fn{k}))
        opts.(fn{k}) = def.(fn{k});
    end
end

if ~isfolder(opts.outputDir)
    mkdir(opts.outputDir);
end
datasetDir = fileparts(opts.datasetPath);
if ~isempty(datasetDir) && ~isfolder(datasetDir)
    mkdir(datasetDir);
end
resultsMat     = fullfile(opts.outputDir, 'simulation_results.mat');
checkpointPath = fullfile(opts.outputDir, 'runSimulation_checkpoint.mat');

% Σημείο ελέγχου: συνέχιση αν δεν άλλαξαν παράμετροι και μοντέλο.
resumeState = [];
if opts.resume && isfile(checkpointPath) && isfile(opts.datasetPath)
    S = load(checkpointPath);
    gateSha = '';
    if ~isempty(opts.mlGatePath) && isfile(opts.mlGatePath)
        gateSha = fileSha256(opts.mlGatePath);
    end
    if isfield(S,'ckpt') && isfield(S.ckpt,'mlGateSha256') && ...
            strcmp(S.ckpt.mlGateSha256, gateSha) && checkpointMatches(S.ckpt.opts, opts)
        % Διακοπή μεταξύ CSV και σημείου ελέγχου: διπλές γραμμές, άρα σταματάμε.
        lastInCsv = max(readmatrix(opts.datasetPath, 'Range', 'A:A', ...
            'NumHeaderLines', 1));
        if lastInCsv ~= S.ckpt.lastRowStep
            error('runSimulation:CheckpointMismatch', ...
                ['The dataset reaches step %d but the checkpoint step %d: the previous ' ...
                 'run was interrupted between the two writes. Delete %s and %s and ' ...
                 'start again.'], ...
                lastInCsv, S.ckpt.lastRowStep, opts.datasetPath, checkpointPath);
        end
        resumeState = S.ckpt;
        fprintf('Resuming from checkpoint: %d of %d s already simulated.\n', ...
            round((resumeState.s - 1)*opts.dtSeconds), opts.simDurationS);
    else
        fprintf(['Checkpoint found with different parameters: ignored, ' ...
                 'the run starts from t = 0.\n']);
    end
end

% Σημεία απόφασης της κατάστασης 2 (δεδομένα του ML): δίπλα στα handover_events.
probesPath = fullfile(fileparts(opts.handoverEventsPath), 'handover_probes.mat');
if isempty(resumeState)
    if isfile(opts.datasetPath),  delete(opts.datasetPath);  end
    if isfile(opts.handoverEventsPath), delete(opts.handoverEventsPath); end
    if isfile(probesPath),        delete(probesPath);        end
    if isfile(resultsMat),        delete(resultsMat);        end
    if isfile(checkpointPath),    delete(checkpointPath);    end
end

wgs84 = wgs84Ellipsoid;


%% ------------------ Τοπολογία σταθμών βάσης ------------------
% Εξαγωνικό πλέγμα (TR 38.901 Πίν. 7.2-1, 7.8-1: UMa, 19 sites, ISD 500 m, 25 m).
bsCenterGeo = [37.9838 23.7275];
bsHeightM   = 25;
hexOffsets  = hexSiteOffsetsM(opts.bsRings, opts.bsIsdM);   % [ανατολικά βόρεια] m
bs_geo = zeros(size(hexOffsets,1), 3);
for b = 1:size(hexOffsets,1)
    [bsLat, bsLon] = reckon(bsCenterGeo(1), bsCenterGeo(2), norm(hexOffsets(b,:)), ...
        atan2d(hexOffsets(b,1), hexOffsets(b,2)), wgs84);
    bs_geo(b,:) = [bsLat bsLon bsHeightM];
end
numBs = size(bs_geo,1);
bsClusterRadiusM = opts.bsRings * opts.bsIsdM;   % απόσταση του πιο μακρινού σταθμού από το κέντρο

% Επόμενος δακτύλιος (χωρίς σταθμό): ορίζει το όριο της περιοχής.
ringOffsets = hexSiteOffsetsM(opts.bsRings + 1, opts.bsIsdM);
ringOffsets = ringOffsets(numBs+1:end,:);
ghost_geo = zeros(size(ringOffsets,1), 2);
for b = 1:size(ringOffsets,1)
    [ghost_geo(b,1), ghost_geo(b,2)] = reckon(bsCenterGeo(1), bsCenterGeo(2), ...
        norm(ringOffsets(b,:)), atan2d(ringOffsets(b,1), ringOffsets(b,2)), wgs84);
end
cellRadiusM = opts.bsIsdM / sqrt(3);   % ακτίνα εξαγώνου (κορυφή)

% Wrap-around: 6 αντίγραφα του πλέγματος· κάθε ζεύξη από το πλησιέστερο.
R = opts.bsRings;
wrapQR = [0 0; 2*R+1 -R; R R+1; -R-1 2*R+1; -(2*R+1) R; -R -(R+1); R+1 -(2*R+1)];
wrapShiftM = opts.bsIsdM * [wrapQR(:,1) + wrapQR(:,2)/2, wrapQR(:,2)*sqrt(3)/2] * hexGridRotation()';
if ~opts.wrapAround
    wrapShiftM = wrapShiftM(1,:);
end
numImg = size(wrapShiftM,1);
bsImageGeo = zeros(numBs, numImg, 2);
for b = 1:numBs
    for k = 1:numImg
        o = hexOffsets(b,:) + wrapShiftM(k,:);
        [bsImageGeo(b,k,1), bsImageGeo(b,k,2)] = reckon(bsCenterGeo(1), bsCenterGeo(2), ...
            norm(o), atan2d(o(1), o(2)), wgs84);
    end
end
% Έλεγχος πλακόστρωσης: χωρίς επικαλύψεις, ίδιος περίγυρος.
if opts.wrapAround
    allImg = reshape(reshape(hexOffsets, numBs, 1, 2) + reshape(wrapShiftM, 1, numImg, 2), [], 2);
    for g = 1:size(ringOffsets,1)
        if min(hypot(allImg(:,1) - ringOffsets(g,1), allImg(:,2) - ringOffsets(g,2))) > 1e-6
            error('runSimulation:WrapAround', 'Wrap-around: position %d of the next ring is not an image of a site.', g);
        end
    end
    dPair = hypot(allImg(:,1) - allImg(:,1)', allImg(:,2) - allImg(:,2)');
    dPair(1:size(dPair,1)+1:end) = Inf;
    if min(dPair(:)) < opts.bsIsdM - 1e-6
        error('runSimulation:WrapAround', 'Wrap-around: overlapping site images.');
    end
    p0 = [123.4 56.7];
    dRef = [];
    for b = 1:numBs
        q = hexOffsets(b,:) + p0;
        dW = min(reshape(hypot(q(1) - allImg(:,1), q(2) - allImg(:,2)), numBs, numImg), [], 2);
        if isempty(dRef)
            dRef = sort(dW);
        elseif max(abs(sort(dW) - dRef)) > 1e-6
            error('runSimulation:WrapAround', 'Wrap-around: the surroundings of site %d differ from those of the central site.', b);
        end
    end
end

ueHeightM     = 1.5;      % m, TR 38.901 Πίν. 7.4.1-1 (υπαίθριος χρήστης)

%% ------------------ Ραδιο-παράμετροι ------------------
% Επίγειο σκέλος: TR 38.901 Πίν. 7.8-1 (στοιχείο 8 dBi + στοιχειοκεραία 10 -> 18 dBi).
simParameters.Carrier = nrCarrierConfig;
simParameters.Carrier.NSizeGrid = 51;
simParameters.Carrier.SubcarrierSpacing = 30;
simParameters.Carrier.CyclicPrefix = 'Normal';
simParameters.CarrierFrequency = 3.5e9;
simParameters.AntennaGain = 8;              % dBi, element gain (TR 38.901 §7.3 Πίν. 7.3-1)
simParameters.NumAntennaElements = 10;      % TR 38.901 Πίν. 7.8-1
simParameters.RxNoiseFigure = 9;            % dB, UE downlink NF (TR 38.901 Πίν. 7.8-1)
simParameters.RxAntTemperature = 290;

simParameters.PathLossModel = '5G-NR';
simParameters.PathLoss = nrPathLossConfig;
simParameters.PathLoss.Scenario = 'UMa';
simParameters.BsImageGeo = [];
if opts.wrapAround
    simParameters.BsImageGeo = bsImageGeo;
end
% 3 τομείς ανά site (30°, 150°, 270°)· κελί c = 3(site-1) + τομέας.
% TR 38.901 Πίν. 7.3-1, 7.8-1· ITU-R M.2412-0 §8.3.
switch opts.bsSectors
    case 3
        sectorBoresightDeg = [30; 150; 270];
    case 1
        sectorBoresightDeg = [];
    otherwise
        error('runSimulation:Sectors', 'bsSectors must be 1 or 3.');
end
numSec   = opts.bsSectors;
numCells = numBs * numSec;
cell_geo = repelem(bs_geo, numSec, 1);
simParameters.CellSite         = repelem((1:numBs)', numSec, 1);
simParameters.CellBoresightDeg = repmat(sectorBoresightDeg, numBs, 1);
simParameters.BsAntenna = struct('ElementGainDbi', simParameters.AntennaGain, ...
    'Theta3dBDeg', 65, 'Phi3dBDeg', 65, 'SlaVDb', 30, 'AmDb', 30, ...
    'NumVertElements', simParameters.NumAntennaElements, 'VertSpacingLambda', 0.5, ...
    'ElecTiltDeg', 102);
simParameters.PathLoss.EnvironmentHeight = 1;
simParameters.TxPower = 49;                 % dBm, conducted (TR 38.901 Πίν. 7.8-1, UMa)
simParameters.EIRP = simParameters.TxPower + simParameters.AntennaGain + ...
                     10*log10(simParameters.NumAntennaElements);   % dBm, composite

% Μοντέλο ισχύος EARTH (Auer et al. 2011, Πίν. 2).
simParameters.Power.NumTrx = 4;   % αλυσίδες ανά τομέα
simParameters.Power.P0     = 130;
simParameters.Power.DeltaP = 4.7;
simParameters.Power.Psleep = 75;

% Κινητικότητα: Event A3 (TS 38.331 §5.5.4.4), ping-pong με MTS (TR 36.839).
simParameters.Mobility.HysteresisDb    = opts.hysteresisDb;
simParameters.Mobility.TimeToTriggerMs = opts.timeToTriggerMs;
simParameters.Mobility.DtSeconds       = opts.dtSeconds;
simParameters.Mobility.PingPongMtsS    = opts.pingPongMtsS;
% Soft LOS (TR 38.901 §7.6.3.3): αποφεύγει τα άλματα LOS <-> NLOS με κινητικότητα.
simParameters.SoftLos = opts.softLosState;
% RLF (TS 38.331 §5.3.10, τιμές TR 36.839 Πίν. 5.2.1.3.1).
simParameters.Mobility.Rlf = struct('QoutDb', opts.rlfQoutDb, 'QinDb', opts.rlfQinDb, ...
    'T310Ms', opts.rlfT310Ms, 'N310', opts.rlfN310, 'N311', opts.rlfN311);
% Αναφορά φόρτου (TS 38.423 §9.1.3.18): χαρακτηριστικά φόρτου της απόφασης ML.
simParameters.Mobility.LoadReportPeriodMs = opts.loadReportPeriodMs;
% MLB (TS 38.300 §15.5.1) και έλεγχος φόρτου στην προσθήκη SN (TS 37.340 §10.2).
simParameters.Mobility.MlbMaxOffsetDb     = opts.mlbMaxOffsetDb;
simParameters.Mobility.SnAddLoadThreshold = opts.snAddLoadThreshold;
% Μοντέλο κίνησης: FTP model 3 (TR 36.872 Πίν. A.1-1) ή full buffer.
if string(opts.trafficModel) == "FTP3" && ~(isfinite(opts.ftpLambdaPerS) && opts.ftpLambdaPerS > 0)
    error('runSimulation:FtpLambda', 'FTP model 3 needs opts.ftpLambdaPerS > 0.');
end
simParameters.Traffic = struct('Model', string(opts.trafficModel), ...
    'PacketBits', opts.ftpPacketMbytes * 8e6, 'LambdaPerS', opts.ftpLambdaPerS);
% Απόφαση HO με ML (TS 38.300 §9.2.3.2.1, TR 37.817 §5.3)· θέλει αρχείο μοντέλου.
mlGateInfo = struct();
simParameters.Mobility.MlGate = [];
% Σημεία απόφασης ανά reportInterval (TS 38.331), με ή χωρίς μοντέλο.
simParameters.Mobility.ProbeSteps = max(1, ceil(opts.mlReportIntervalMs/(opts.dtSeconds*1000)));
if ~isempty(opts.mlGatePath) && isfile(opts.mlGatePath)
    [simParameters.Mobility.MlGate, mlGateInfo] = loadHandoverGate(opts.mlGatePath, ...
        max(1, ceil(opts.mlReportIntervalMs/(opts.dtSeconds*1000))));
end
hasMlGate = ~isempty(simParameters.Mobility.MlGate);

% Δορυφόρος: TR 38.821 Set-1, LEO-600, S-band (Πίν. 6.1.1.1-1, 6.1.3.2-1).
% Δεδομένο η πυκνότητα EIRP· εύρος ανά δέσμη 30/FRF MHz (Πίν. 6.1.1.1-5).
satAltitude = 600e3;
satParameters.CarrierFrequency = 2.0e9;
satParameters.FreqReuse = opts.satFreqReuse;
satParameters.Bandwidth = 30e6 / satParameters.FreqReuse;
satParameters.AntennaGain = 30;
satParameters.EirpDensityDbwPerMHz = 34;
satParameters.EIRP = satParameters.EirpDensityDbwPerMHz + 10*log10(satParameters.Bandwidth/1e6) + 30;
satParameters.TxPower = satParameters.EIRP - satParameters.AntennaGain;
satParameters.MinElevationDeg = 20;   % μάσκα ανύψωσης: TR 38.811 Πίν. 4.5-2 (Non GSO, 10°-30°)
% Κανάλι: TR 38.811 §6.6.1-6.6.2 (LOS, SF, CL), §6.6.4 (αέρια), §6.7.2 (K).
satParameters.ChannelModel = string(opts.satChannelModel);
satParameters.NtnScenario  = string(opts.ntnScenario);

satParameters.Power.Pfix  = 0;       % W, ισχύς εκτός ενισχυτή (αισιόδοξη υπόθεση)
satParameters.Power.EtaPA = 0.4;

%% ------------------ Πεδίο ισχύος επίγειων μοντέλων ------------------
% TR 38.901 Πίν. 7.4.1-1, ελέγχεται σε κάθε βήμα.
d2dMinM = 10;
d2dMaxM = 5000;

% Χρήστες ομοιόμορφα στις κυψέλες (TR 38.901 Πίν. 7.2-1) και σε όλη την κίνηση
% >= 35 m από κάθε σταθμό (ελάχιστη απόσταση BS-UT του UMa, TR 38.901 Πίν. 7.2-1).
% Κατηγορία ταχύτητας ανά χρήστη, σταθερή σε όλη την εκτέλεση (M.2412-0 Πίν. 5: ίδια ταχύτητα
% για όλους της ίδιας κατηγορίας). Ανάθεση με εναλλαγή δεικτών, ώστε το μερίδιο να είναι
% ακριβές και να μη συγκεντρώνεται σε κάποια κελιά.
if numel(opts.ueSpeedKmh) ~= numel(opts.ueSpeedShare) || numel(opts.ueSpeedKmh) > 2 || ...
        abs(sum(opts.ueSpeedShare) - 1) > 1e-9
    error('runSimulation:SpeedClasses', ...
        'ueSpeedKmh and ueSpeedShare need 1 or 2 classes with shares summing to 1.');
end
ueClass = ones(opts.numUsers, 1);
if numel(opts.ueSpeedKmh) == 2
    uIdx = (1:opts.numUsers)';
    ueClass(floor(uIdx*opts.ueSpeedShare(2)) > floor((uIdx-1)*opts.ueSpeedShare(2))) = 2;
end
ueSpeedKmhVec = reshape(opts.ueSpeedKmh(ueClass), [], 1);
ueSpeedMps = ueSpeedKmhVec / 3.6;
userRMinM  = 35;
if ~opts.wrapAround
    error('runSimulation:WrapAroundRequired', ...
        'The continuous run needs wrap-around (TR 38.901): without it the UEs leave the layout.');
end
% Διανύσματα του πλέγματος των αντιγράφων και όλες οι εικόνες των sites, [ανατολικά βόρεια] m.
wrapLatticeM = wrapShiftM(2:end,:);
siteImgXY = reshape(reshape(hexOffsets, numBs, 1, 2) + reshape(wrapShiftM, 1, numImg, 2), [], 2);
if 2*bsClusterRadiusM + cellRadiusM > d2dMaxM
    error('runSimulation:LayoutTooLarge', ...
        ['With %d rings and ISD %g m some link would leave the UMa validity range ' ...
         '[%d, %d] m (TR 38.901 Table 7.4.1-1). Reduce bsRings.'], ...
        opts.bsRings, opts.bsIsdM, d2dMinM, d2dMaxM);
end


%% ------------------ Μέτρηση ------------------
% M_n: μέσος όρος 200 ms (TS 38.133 Πίν. 9.2.5.2-1, δείγματα κατά Clarke).
% Φίλτρο L3 (TS 38.331 §5.5.3.2) προσαρμοσμένο στο βήμα· k = 0: χωρίς φίλτρο.
cLight = physconst('LightSpeed');
if opts.measAveraging
    nAvgTerrCls = arrayfun(@(v) effectiveSamplesClarke( ...
        v/3.6*simParameters.CarrierFrequency/cLight, opts.dtSeconds), opts.ueSpeedKmh);
    nAvgSatCls  = arrayfun(@(v) effectiveSamplesClarke( ...
        v/3.6*satParameters.CarrierFrequency/cLight, opts.dtSeconds), opts.ueSpeedKmh);
else
    nAvgTerrCls = ones(size(opts.ueSpeedKmh));
    nAvgSatCls  = ones(size(opts.ueSpeedKmh));
end
simParameters.Meas.NAvg = reshape(nAvgTerrCls(ueClass), [], 1);   % ανά χρήστη
satParameters.Meas.NAvg = reshape(nAvgSatCls(ueClass), [], 1);
if opts.l3FilterK <= 0
    l3Alpha = 1;
else
    aAtX    = 2^(-opts.l3FilterK/4);
    l3Alpha = 1 - (1 - aAtX)^(opts.dtSeconds*1000/opts.measPeriodMs);
end
simParameters.Meas.L3Alpha = l3Alpha;
satParameters.Meas.L3Alpha = l3Alpha;

%% ------------------ Αστερισμός LEO (Walker-Delta, κυκλικές Κεπλεριανές τροχιές) ------------------
% TR 38.821 §6.1.4.2 Option-1: αστερισμός αναφοράς. Ύψος 600 km (TR 38.821 Set-1,
% LEO-600), κλίση 53° (στοιχεία εφημερίδας TR 38.821 Πίν. 7.3.6.1-1, εκκεντρότητα 0).
% T/P/F: το μικρότερο T για το οποίο υπάρχει σε όλη τη διάρκεια δορυφόρος >= 20°
% σε όλη την περιοχή (υπολογισμός της μελέτης· η έκθεση δεν ορίζει αστερισμό).
muEarth    = 3.986004418e14;   % m^3/s^2
Re         = 6378137;          % m, ισημερινή ακτίνα WGS84
omegaEarth = 7.2921150e-5;     % rad/s
inclDeg    = 53;               % μοίρες
a          = Re + satAltitude;
orbitalPeriodS = 2*pi*sqrt(a^3/muEarth);
meanMotion     = 2*pi/orbitalPeriodS;
groundSpeedMps = meanMotion * Re;

satsPerPlane = opts.walkerT / opts.walkerP;
if satsPerPlane ~= round(satsPerPlane)
    error('runSimulation:Walker', 'walkerT (%d) must be a multiple of walkerP (%d).', ...
        opts.walkerT, opts.walkerP);
end
kSat = (0:opts.walkerT-1)';
pSat = floor(kSat / satsPerPlane);
sSat = mod(kSat, satsPerPlane);
walker = struct('Raan', 2*pi*pSat/opts.walkerP, ...
    'U0', 2*pi*sSat/satsPerPlane + 2*pi*opts.walkerF*pSat/opts.walkerT, ...
    'Incl', deg2rad(inclDeg), 'A', a, 'N', meanMotion, 'We', omegaEarth);
numSatsAll = opts.walkerT;

centerLat = mean(bs_geo(:,1));
centerLon = mean(bs_geo(:,2));
[cx, cy, cz] = geodetic2ecef(wgs84, centerLat, centerLon, 0);
centerEcef = [cx cy cz];
centerUp   = [cosd(centerLat)*cosd(centerLon), cosd(centerLat)*sind(centerLon), sind(centerLat)];

% Έλεγχος κάλυψης σε όλη τη διάρκεια (κάθε 5 s): μέγιστη ανύψωση από το κέντρο.
tChk = 0:5:opts.simDurationS;
minMaxElevDeg = Inf;
for i = 1:numel(tChk)
    elC = satElevationDeg(walkerEcef(walker, tChk(i)), centerEcef, centerUp);
    minMaxElevDeg = min(minMaxElevDeg, max(elC));
end


%% ------------------ Δείκτες της εκτέλεσης ------------------
kpiNames = {'MeanCapacity_Mbps','MeanSinr_dB','FracServed','FracSatellite','MeanBitPerJouleRf'};
numKpi = numel(kpiNames);

%% ------------------ Διαμόρφωση ------------------
% Μία: πολυσυνδεσιμότητα MR-DC (TS 37.340)· με μοντέλο, η απόφαση HO του MN περνά από το ML.
policyNames   = {'MultiConn'};
policyMetrics = {'MeanCapacity_Mbps','TotalRate_Mbps','FracServed', ...
                 'FracBelowTarget','FracOutage','BitPerJouleRf','Spectrum_MHz', ...
                 'HoRate_perUserMin','HoRateTerrTerr_perUserMin', ...
                 'HoRateTerrSat_perUserMin','HoRateSatSat_perUserMin', ...
                 'PingPongRate_perUserMin','RlfRate_perUserMin', ...
                 'RlfRateTerr_perUserMin','RlfRateSat_perUserMin', ...
                 'HoFailRate_perUserMin','FracSatellite', ...
                 'FracMultiConn','SnAddRate_perUserMin','SnChangeRate_perUserMin', ...
                 'ScgFailRate_perUserMin','SnReleaseRate_perUserMin','RuTerr','RuSat'};
if hasMlGate
    policyMetrics{end+1} = 'HoEarlyRate_perUserMin';
end
numPolicy       = numel(policyNames);
numPolicyMetric = numel(policyMetrics);

%% ------------------ Συνεχής εκτέλεση ------------------
numSteps   = round(opts.simDurationS/opts.dtSeconds);       % t = 0 .. simDurationS - dt
chunkSteps = round(opts.chunkS/opts.dtSeconds);
numChunks  = ceil(numSteps/chunkSteps);
numUsers   = opts.numUsers;
stepM      = ueSpeedMps * opts.dtSeconds;

% Καταγραφή των handovers του MN (εκπαίδευση του LSTM).
hoLogPolicies = policyNames;
% Ιστορικό μέτρησης 2 s (δείγματα t, t-1 s, t-2 s· Aggarwal et al.).
hoHistW = 2*round(1/opts.dtSeconds) + 1;

fprintf('ISTN system-level simulation: 5G NR UMa (TN) + LEO-600 (NTN)\n');
fprintf('  One continuous run: %.0f s (%.2f h), %d UEs | time step = %g s\n', ...
    opts.simDurationS, opts.simDurationS/3600, numUsers, opts.dtSeconds);
for c = 1:numel(opts.ueSpeedKmh)
    fprintf('  UE class %d: %d UEs (%.0f%%) at %g km/h | displacement per step %.3f m (M.2412-0 Annex 1 §5.3.2 limit: 1 m)\n', ...
        c, sum(ueClass == c), 100*mean(ueClass == c), opts.ueSpeedKmh(c), opts.ueSpeedKmh(c)/3.6*opts.dtSeconds);
end
fprintf('  TN: %d sites x %d sectors = %d cells (hexagonal layout, ISD %g m, wrap-around) | UEs >= %.0f m from every site\n', ...
    numBs, numSec, numCells, opts.bsIsdM, userRMinM);
fprintf('  NTN: Walker-Delta %g°: %d/%d/%d at %.0f km | orbital period %.0f s | ground-track speed %.0f m/s | FRF = %d (%.0f MHz per beam)\n', ...
    inclDeg, opts.walkerT, opts.walkerP, opts.walkerF, satAltitude/1e3, orbitalPeriodS, groundSpeedMps, ...
    opts.satFreqReuse, satParameters.Bandwidth/1e6);
if satParameters.ChannelModel == "38.811"
    fprintf('  NTN channel: TR 38.811 %s scenario (LOS probability, shadow fading, clutter loss, Rician K)\n', ...
        satParameters.NtnScenario);
else
    fprintf('  NTN channel: %s\n', satParameters.ChannelModel);
end
fprintf('  Lowest elevation of the highest satellite over the run (area centre, every 5 s): %.2f° (mask %g°)\n', ...
    minMaxElevDeg, satParameters.MinElevationDeg);
fprintf('  Event A3: hysteresis = %.1f dB | time-to-trigger = %d ms (%d steps)\n', ...
    opts.hysteresisDb, opts.timeToTriggerMs, ...
    max(1, ceil(opts.timeToTriggerMs/(opts.dtSeconds*1000))));
fprintf('  Measurement: independent samples per step (TN / NTN) per UE class: %s | L3 filter k = %d -> a = %.3f\n\n', ...
    strjoin(arrayfun(@(c) sprintf('%d / %d', nAvgTerrCls(c), nAvgSatCls(c)), 1:numel(nAvgTerrCls), ...
    'UniformOutput', false), ', '), opts.l3FilterK, l3Alpha);

mlGateSha256 = '';
if hasMlGate
    mlGateSha256 = mlGateInfo.Sha256;
end

% -- Κατάσταση της εκτέλεσης (νέα ή από σημείο ελέγχου) --
if isempty(resumeState)
    rng(opts.rngSeed, 'twister');
    % Χρήστες: θέση ομοιόμορφη στις κυψέλες, τυχαία κατεύθυνση (M.2412-0 §8.4).
    user_xy = zeros(numUsers, 2);
    walkAzimuthDeg = zeros(numUsers, 1);
    for u = 1:numUsers
        [uLat, uLon, walkAzimuthDeg(u)] = randUserAndHeading(bsCenterGeo, bs_geo, ghost_geo, ...
            reshape(bsImageGeo, [], 2), wgs84, bsClusterRadiusM + cellRadiusM, userRMinM, 0);
        [dU, azU] = distance(bsCenterGeo(1), bsCenterGeo(2), uLat, uLon, wgs84);
        user_xy(u,:) = wrapToCell(dU*[sind(azU) cosd(azU)], wrapLatticeM);
    end
    st0 = 1;
    channelState = [];
    decisionState = [];
    prevServingNode = strings(numUsers,1);
    hoHist = struct('Bs', nan(hoHistW, numUsers, numCells), ...
        'Sat', nan(hoHistW, numUsers, numSatsAll), ...
        'Elev', nan(hoHistW, numUsers, numSatsAll), 'Dist', nan(numUsers, numCells));
    acc = struct('kpiSum', zeros(1,numKpi), 'kpiCnt', zeros(1,numKpi), ...
        'polSum', zeros(numPolicy, numPolicyMetric), 'polCnt', zeros(numPolicy, numPolicyMetric));
    chunkPol = nan(numChunks, numPolicy, numPolicyMetric);
    EV = newEventStore(numel(handoverEventNumNames()), hoHistW);
    openEv = struct();
    for pL = hoLogPolicies
        openEv.(pL{1}) = struct('Row', zeros(0,1), 'User', zeros(0,1), 'To', strings(0,1), 'Step', zeros(0,1));
    end
    PR = newEventStore(numel(handoverEventNumNames()), hoHistW);
    openPr = openEv;
    totalRows     = 0;
    lastRowStep   = 0;
    checksRun     = 0;
    gateChecksRun = 0;
    refSnapshot   = struct();
    refChunkTable = table();
    refBestElev   = -Inf;
    pktThr = zeros(0,1); pktDelay = zeros(0,1);
else
    R0 = resumeState;
    rng(R0.rngState);
    user_xy = R0.user_xy;           walkAzimuthDeg = R0.walkAzimuthDeg;
    st0 = R0.s;                     channelState = R0.channelState;
    decisionState = R0.decisionState; prevServingNode = R0.prevServingNode;
    hoHist = R0.hoHist;             acc = R0.acc;
    chunkPol = R0.chunkPol;         EV = R0.EV;
    openEv = R0.openEv;             totalRows = R0.totalRows;
    PR = R0.PR;                     openPr = R0.openPr;
    lastRowStep = R0.lastRowStep;   checksRun = R0.checksRun;
    gateChecksRun = R0.gateChecksRun; refSnapshot = R0.refSnapshot;
    refChunkTable = R0.refChunkTable; refBestElev = R0.refBestElev;
    pktThr = R0.pktThr;             pktDelay = R0.pktDelay;
    clear R0 resumeState;
end

tWall = tic;
s = st0;
while s <= numSteps
    chunkIdx = ceil(s/chunkSteps);
    sEnd = min(chunkIdx*chunkSteps, numSteps);
    nChunkSteps = sEnd - s + 1;
    fullRes = (chunkIdx == 1);   % το πρώτο τμήμα γράφεται και σε πλήρη ανάλυση (αναφορά)
    numBuf = zeros(nChunkSteps*numUsers, 24);
    strBuf = strings(nChunkSteps*numUsers, 6);
    rowPtr = 0;
    cSum = zeros(numPolicy, numPolicyMetric);
    cCnt = zeros(numPolicy, numPolicyMetric);

    for s = s:sEnd
        t = (s-1)*opts.dtSeconds;

        % --- Δορυφόροι: όσοι είναι πάνω από τον ορίζοντα του κέντρου ---
        satEcef = walkerEcef(walker, t);
        elC = satElevationDeg(satEcef, centerEcef, centerUp);
        act = elC >= 0;
        sat_geo = nan(numSatsAll, 3);
        [sLat, sLon, sAlt] = ecef2geodetic(wgs84, satEcef(act,1), satEcef(act,2), satEcef(act,3));
        sat_geo(act,:) = [sLat sLon sAlt];

        % --- Χρήστες ---
        user_geo = zeros(numUsers, 3);
        [user_geo(:,1), user_geo(:,2)] = reckon(bsCenterGeo(1), bsCenterGeo(2), ...
            hypot(user_xy(:,1), user_xy(:,2)), atan2d(user_xy(:,1), user_xy(:,2)), wgs84);
        user_geo(:,3) = ueHeightM;
        checksRun = checksRun + 1;
        validateUserState(user_geo, bsImageGeo, wgs84, ueHeightM, d2dMinM, d2dMaxM, ...
            userRMinM, s);

        prevDecisionState = decisionState;
        [bestNodeVec, bestNodeTypeVec, bestDistanceVec, bestPathLossVec, ...
            bestSinrDbVec, capacityMbpsVec, bestElevationDegVec, ...
            nodePowerWattsVec, energyPerBitUJVec, ...
            bestBsSinrDbVec, bestBsDistanceVec, bestBsPathLossVec, ...
            satSlantRangeVec, satElevationVec, satPathLossVec, satSinrDbVec, ...
            channelState, networkEnergy, serviceStateVec, throughputMbpsVec, ...
            bsReasonVec, satReasonVec, policyKpis, decisionState] = ...
            simulateScenario(cell_geo, user_geo, sat_geo, wgs84, simParameters, ...
                             satParameters, channelState, prevDecisionState);

        % --- Handovers: ιστορικό, έκβαση των ανοιχτών, νέες εντολές ---
        slot = mod(s-1, hoHistW) + 1;
        hoHist.Bs(slot,:,:)   = channelState.FiltSinrBs_dB;
        hoHist.Sat(slot,:,:)  = channelState.FiltSinrSat_dB;
        hoHist.Elev(slot,:,:) = channelState.SatElev_deg;
        hoHist.Dist           = channelState.BsDist_m;
        [EV, openEv] = closeHandoverEvents(EV, openEv, hoLogPolicies, decisionState, s, opts.dtSeconds);
        [PR, openPr] = closeProbeEvents(PR, openPr, hoLogPolicies, decisionState);
        if ~isempty(prevDecisionState)
            [evNum, evStr, ~, evSeq] = logHandoverEvents(hoLogPolicies, prevDecisionState, ...
                decisionState, hoHist, hoHistW, s, opts.dtSeconds, numUsers, "Attempt");
            [EV, openEv] = addHandoverEvents(EV, openEv, evNum, evStr, evSeq, s);
            [evNum, evStr, nGate, evSeq] = logHandoverEvents(hoLogPolicies, prevDecisionState, ...
                decisionState, hoHist, hoHistW, s, opts.dtSeconds, numUsers, "Probe");
            gateChecksRun = gateChecksRun + nGate;
            [PR, openPr] = addProbeEvents(PR, openPr, evNum, evStr, evSeq, s);
        end

        % --- FTP 3: πακέτα που ολοκληρώθηκαν (ρυθμός και καθυστέρηση) ---
        dp = decisionState.(policyNames{1}).DonePkt;
        if ~isempty(dp)
            pktThr   = [pktThr; dp(:,2)];   %#ok<AGROW>
            pktDelay = [pktDelay; dp(:,3)]; %#ok<AGROW>
        end

        % --- Δείκτες του βήματος ---
        for pI = 1:numPolicy
            ps = policyKpis.(policyNames{pI});
            for mI = 1:numPolicyMetric
                v = ps.(policyMetrics{mI});
                if isfinite(v)
                    cSum(pI,mI) = cSum(pI,mI) + v;
                    cCnt(pI,mI) = cCnt(pI,mI) + 1;
                end
            end
        end

        % --- Φορτίο κόμβου ---
        [~, ~, nodeGrp] = unique(bestNodeVec);
        nodeCount   = accumarray(nodeGrp(:), 1);
        nodeLoadVec = nodeCount(nodeGrp(:));
        nodeLoadVec(bestNodeTypeVec == "Outage") = 0;

        snVec = decisionState.(policyNames{1}).SnNode;
        validateOutputs(bestNodeTypeVec, capacityMbpsVec, throughputMbpsVec, ...
            nodeLoadVec, bestSinrDbVec, snVec ~= "" & snVec ~= "None", s);

        % --- Κατάσταση ζεύξης και κόστος διακοπής (TR 38.821 §7.3.2.1.1) ---
        linkStateVec      = repmat("Stable", numUsers, 1);
        interruptionMsVec = zeros(numUsers,1);
        for u = 1:numUsers
            curr = bestNodeVec(u);
            prev = prevServingNode(u);
            if curr == "None"
                linkStateVec(u) = "Outage";
            elseif prev ~= "" && prev ~= "None" && curr ~= prev
                linkStateVec(u) = "InTransition";
                interruptionMsVec(u) = 2 * (2*bestDistanceVec(u)/cLight) * 1e3;
            end
        end
        prevServingNode = bestNodeVec;
        lostFraction = min(interruptionMsVec/1e3/opts.dtSeconds, 1);
        deliveredMbpsVec = throughputMbpsVec .* (1 - lostFraction);

        % --- Δείκτες της εκτέλεσης ---
        served = bestNodeTypeVec ~= "Outage";
        kv = [sum(capacityMbpsVec(served), 'omitnan'), sum(bestSinrDbVec(served), 'omitnan'), ...
              sum(serviceStateVec == "Served"), sum(bestNodeTypeVec == "Satellite"), ...
              networkEnergy.BitPerJouleRf];
        kn = [sum(served & isfinite(capacityMbpsVec)), sum(served & isfinite(bestSinrDbVec)), ...
              numUsers, numUsers, isfinite(networkEnergy.BitPerJouleRf)];
        kv(~isfinite(kv)) = 0;
        acc.kpiSum = acc.kpiSum + kv;
        acc.kpiCnt = acc.kpiCnt + kn;

        % --- Γραμμές του dataset ---
        if fullRes || mod(s-1, opts.datasetStride) == 0
            idx = rowPtr + (1:numUsers);
            numBuf(idx,:) = [repmat(s,numUsers,1), repmat(t,numUsers,1), ...
                (1:numUsers)', repmat(numUsers,numUsers,1), ...
                user_geo(:,1), user_geo(:,2), walkAzimuthDeg, ...
                bestDistanceVec, bestPathLossVec, bestSinrDbVec, capacityMbpsVec, ...
                bestElevationDegVec, nodePowerWattsVec, energyPerBitUJVec, nodeLoadVec, ...
                deliveredMbpsVec, interruptionMsVec, ...
                bestBsSinrDbVec, bestBsDistanceVec, bestBsPathLossVec, ...
                satSinrDbVec, satElevationVec, satSlantRangeVec, satPathLossVec];
            strBuf(idx,:) = [bestNodeVec, bestNodeTypeVec, serviceStateVec, ...
                bsReasonVec, satReasonVec, linkStateVec];
            rowPtr = rowPtr + numUsers;
        end

        % --- Στιγμιότυπο αναφοράς: μέγιστη ανύψωση στο πρώτο τμήμα ---
        if fullRes && max(elC) > refBestElev
            refBestElev = max(elC);
            refSnapshot = struct('user_geo',user_geo,'sat_geo',sat_geo(act,:), ...
                'bestNodeVec',bestNodeVec,'bestNodeTypeVec',bestNodeTypeVec, ...
                'bestDistanceVec',bestDistanceVec,'bestPathLossVec',bestPathLossVec, ...
                'bestSinrDbVec',bestSinrDbVec,'capacityMbpsVec',capacityMbpsVec, ...
                'bestElevationDegVec',bestElevationDegVec, ...
                'nodePowerWattsVec',nodePowerWattsVec,'energyPerBitUJVec',energyPerBitUJVec, ...
                'Time_s', t);
        end

        % --- Κίνηση χρηστών προς το επόμενο βήμα ---
        [user_xy, walkAzimuthDeg] = moveUsers(user_xy, walkAzimuthDeg, stepM, ...
            wrapLatticeM, siteImgXY, userRMinM);
    end
    s = sEnd + 1;

    % -- Τέλος τμήματος: δείκτες, εγγραφή, σημείο ελέγχου --
    acc.polSum = acc.polSum + cSum;
    acc.polCnt = acc.polCnt + cCnt;
    chunkPol(chunkIdx,:,:) = cSum ./ max(cCnt, 1) + 0./(cCnt > 0);   % NaN χωρίς τιμές

    numBuf = numBuf(1:rowPtr,:);
    strBuf = strBuf(1:rowPtr,:);
    if fullRes
        refChunkTable = buildRunTable(numBuf, strBuf);
    end
    keep = mod(numBuf(:,1) - 1, opts.datasetStride) == 0;
    chunkRows = buildRunTable(numBuf(keep,:), strBuf(keep,:));
    if lastRowStep == 0
        writetable(chunkRows, opts.datasetPath);
    else
        writetable(chunkRows, opts.datasetPath, 'WriteMode', 'append');
    end
    totalRows = totalRows + height(chunkRows);
    if height(chunkRows) > 0
        lastRowStep = chunkRows.Step(end);
    end
    clear chunkRows numBuf strBuf;

    elapsedS = toc(tWall);
    doneFrac = (s - st0) / max(numSteps - st0 + 1, 1);
    fprintf(['  t = %6.0f / %.0f s | rows %8d | HO events %7d | mean UE rate %6.2f Mbps | ' ...
             'on NTN %5.1f%% | %.1f min elapsed, ~%.1f min left\n'], ...
        (s-1)*opts.dtSeconds, opts.simDurationS, totalRows, EV.n, ...
        acc.kpiSum(1)/max(acc.kpiCnt(1),1), 100*acc.kpiSum(4)/max(acc.kpiCnt(4),1), ...
        elapsedS/60, elapsedS/60*(1 - doneFrac)/max(doneFrac, eps));

    ckpt = struct('s', s, 'rngState', rng, 'user_xy', user_xy, ...
        'walkAzimuthDeg', walkAzimuthDeg, 'channelState', channelState, ...
        'decisionState', decisionState, 'prevServingNode', prevServingNode, ...
        'hoHist', hoHist, 'acc', acc, 'chunkPol', chunkPol, 'EV', EV, 'openEv', openEv, ...
        'PR', PR, 'openPr', openPr, ...
        'totalRows', totalRows, 'lastRowStep', lastRowStep, 'checksRun', checksRun, ...
        'gateChecksRun', gateChecksRun, 'refSnapshot', refSnapshot, ...
        'refChunkTable', refChunkTable, 'refBestElev', refBestElev, ...
        'pktThr', pktThr, 'pktDelay', pktDelay, ...
        'opts', opts, 'mlGateSha256', mlGateSha256);
    save(checkpointPath, 'ckpt', '-v7.3');
    clear ckpt;
end

%% ------------------ Μέσοι όροι της εκτέλεσης ------------------
polMean = acc.polSum ./ max(acc.polCnt, 1) + 0./(acc.polCnt > 0);   % NaN χωρίς τιμές
[polMean3, policyMetricsAll] = addDerivedMetrics(reshape(polMean, 1, numPolicy, numPolicyMetric), policyMetrics);
polMean = reshape(polMean3, numPolicy, []);
[chunkPolAll, ~] = addDerivedMetrics(chunkPol, policyMetrics);
policyMetrics = policyMetricsAll;

policyTable = array2table(polMean, 'VariableNames', policyMetrics);
policyTable = addvars(policyTable, string(policyNames(:)), 'Before', 1, 'NewVariableNames', {'Policy'});

% Εξέλιξη ανά τμήμα (ChunkID), για τα γραφήματα χρονικής εξέλιξης.
cId  = repelem((1:numChunks)', numPolicy, 1);
cEnd = min(cId*chunkSteps, numSteps)*opts.dtSeconds;
cPol = repmat(string(policyNames(:)), numChunks, 1);
cVal = reshape(permute(chunkPolAll, [2 1 3]), numChunks*numPolicy, []);
chunkTable = array2table(cVal, 'VariableNames', policyMetrics);
chunkTable = addvars(chunkTable, cId, cEnd, cPol, 'Before', 1, ...
    'NewVariableNames', {'ChunkID','ChunkEnd_s','Policy'});

simulatedTimeS = numSteps*opts.dtSeconds;
mcTxt = 'Multi-connectivity (MR-DC)';
if hasMlGate
    mcTxt = [mcTxt ' + ML'];
end
fprintf('\n  %s: mean over the whole run (%.0f s, %d UEs)\n', mcTxt, simulatedTimeS, numUsers);
iHo      = find(strcmp(policyMetrics, 'HoRate_perUserMin'), 1);
iPpFrac  = find(strcmp(policyMetrics, 'PingPongFrac'), 1);
iRlf     = find(strcmp(policyMetrics, 'RlfRate_perUserMin'), 1);
iHofFrac = find(strcmp(policyMetrics, 'HoFailFrac'), 1);
iSatFrac = find(strcmp(policyMetrics, 'FracSatellite'), 1);
fprintf('    %-18s %12s %12s %12s %10s %14s %10s %14s %10s\n', 'Configuration', 'Thr. [Mbps]', 'SE target', 'No link', ...
    'On NTN', 'HO/UE/min', 'Ping-pong', 'RLF/UE/min', 'HOF ratio');
for pI = 1:numPolicy
    fprintf('    %-18s %12.2f %11.1f%% %11.2f%% %9.1f%% %14.3f %9.1f%% %14.3f %9.1f%%\n', policyNames{pI}, ...
        polMean(pI,2), 100*polMean(pI,3), 100*polMean(pI,5), 100*polMean(pI,iSatFrac), ...
        polMean(pI,iHo), 100*polMean(pI,iPpFrac), polMean(pI,iRlf), 100*polMean(pI,iHofFrac));
end
iRuT = find(strcmp(policyMetrics, 'RuTerr'), 1);
iRuS = find(strcmp(policyMetrics, 'RuSat'), 1);
fprintf('    Resource utilization: TN cells %.1f%% | satellites with UEs %.1f%%\n', ...
    100*polMean(1,iRuT), 100*polMean(1,iRuS));
if string(opts.trafficModel) == "FTP3"
    pktPct = prctile(pktThr, [5 50 95]);
    fprintf(['    FTP model 3 (%.1f Mbytes, lambda = %.3g /s per UE): %d packets | ' ...
             'UE throughput 5%%/50%%/95%% = %.2f / %.2f / %.2f Mbps | mean delay %.2f s\n'], ...
        opts.ftpPacketMbytes, opts.ftpLambdaPerS, numel(pktThr), pktPct, mean(pktDelay));
end
fprintf('\n');
if hasMlGate
    fprintf('  ML handover gate: features identical to the logged ones in %d handover decisions\n', ...
        gateChecksRun);
end

%% ------------------ Σύνοψη ------------------
summary = struct();
summary.simulatedTime_s = simulatedTimeS;
summary.numSteps        = numSteps;
summary.numUsers        = numUsers;
summary.numRows         = totalRows;
summary.checksRun       = checksRun;
summary.minMaxSatElevation_deg = minMaxElevDeg;
summary.ruTerr = polMean(1, find(strcmp(policyMetrics, 'RuTerr'), 1));
summary.ruSat  = polMean(1, find(strcmp(policyMetrics, 'RuSat'), 1));
summary.numPackets = numel(pktThr);
if ~isempty(pktThr)
    summary.ueThroughputP5_Mbps  = prctile(pktThr, 5);
    summary.ueThroughputP50_Mbps = prctile(pktThr, 50);
    summary.ueThroughputP95_Mbps = prctile(pktThr, 95);
    summary.meanPacketDelay_s    = mean(pktDelay);
end
kpiMean = acc.kpiSum ./ max(acc.kpiCnt, 1);
for k = 1:numKpi
    summary.(kpiNames{k}) = kpiMean(k);
end
fprintf('\n--- Summary (mean over the whole run) ---\n');
for k = 1:numKpi
    fprintf('    %-20s %10.4f\n', kpiNames{k}, kpiMean(k));
end
fprintf('  Simulated time: %.0f s (%.2f h) | %d UEs | wall time %.1f min\n', ...
    simulatedTimeS, simulatedTimeS/3600, numUsers, toc(tWall)/60);
fprintf('  Dataset rows: %d -> %s\n', totalRows, opts.datasetPath);
fprintf('  UE state checks: %d steps, all passed\n', checksRun);

if ~isempty(fieldnames(refSnapshot))
    fprintf('\n--- Reference instant (highest satellite elevation in the first %g s, t = %.1f s) ---\n', ...
        opts.chunkS, refSnapshot.Time_s);
    printUserTable(size(refSnapshot.user_geo,1), refSnapshot.bestNodeVec, refSnapshot.bestNodeTypeVec, ...
        refSnapshot.bestDistanceVec, refSnapshot.bestPathLossVec, refSnapshot.bestSinrDbVec, ...
        refSnapshot.capacityMbpsVec, refSnapshot.bestElevationDegVec, ...
        refSnapshot.nodePowerWattsVec, refSnapshot.energyPerBitUJVec);
end

%% ------------------ Αποθήκευση και γραφήματα ------------------
% Αποτελέσματα + plotInfo για την plotResults· το dataset μόνο με SHA-256.
plotInfo = struct('simDurationS', simulatedTimeS, 'numUsers', numUsers, 'chunkS', opts.chunkS, ...
    'walker', [opts.walkerT opts.walkerP opts.walkerF], 'kpiNames', {kpiNames}, ...
    'pingPongMtsS', opts.pingPongMtsS, 'mlActive', hasMlGate, ...
    'rlfQoutDb', opts.rlfQoutDb, 'rlfQinDb', opts.rlfQinDb, 'rlfT310Ms', opts.rlfT310Ms, ...
    'hysteresisDb', opts.hysteresisDb, 'timeToTriggerMs', opts.timeToTriggerMs, ...
    'gate', [], 'mlReportIntervalMs', opts.mlReportIntervalMs, ...
    'satMinElevationDeg', satParameters.MinElevationDeg, 'refSnapshot', refSnapshot, ...
    'cellGeo', cell_geo, 'numCells', numCells, 'bsIsdM', opts.bsIsdM, ...
    'cellBoresightDeg', simParameters.CellBoresightDeg);
if hasMlGate
    plotInfo.gate = struct('Type', 'LSTM', 'Hidden', mlGateInfo.Hidden, ...
        'Threshold', mlGateInfo.Threshold);
end
save(resultsMat, 'refChunkTable', 'chunkTable', 'policyTable', 'summary', 'plotInfo', '-v7.3');
fprintf('\n');
outFiles = [{resultsMat}, plotResults(resultsMat, opts.outputDir)];

%% ------------------ Handovers: κλείσιμο και αποθήκευση ------------------
EV = finishOpenEvents(EV, openEv, numSteps, opts.dtSeconds);
PR = finishOpenEvents(PR, struct(), numSteps, opts.dtSeconds);   % ανοιχτά: Outcome "OPEN"
hoMeta = struct( ...
    'dtSeconds', opts.dtSeconds, 'simDurationS', simulatedTimeS, 'numUsers', numUsers, ...
    'pingPongMtsS', opts.pingPongMtsS, ...
    'pingPongMaxStay_s', max(1, ceil(opts.pingPongMtsS/opts.dtSeconds - 1e-9) - 1)*opts.dtSeconds, ...
    'hysteresisDb', opts.hysteresisDb, ...
    'timeToTriggerMs', opts.timeToTriggerMs, 'rngSeed', opts.rngSeed, ...
    'rlfQoutDb', opts.rlfQoutDb, 'rlfQinDb', opts.rlfQinDb, 'rlfT310Ms', opts.rlfT310Ms, ...
    'rlfN310', opts.rlfN310, 'rlfN311', opts.rlfN311, ...
    'probeSteps', simParameters.Mobility.ProbeSteps, ...
    'policies', {hoLogPolicies});
saveHandoverEvents(PR, probesPath, hoMeta);
saveHandoverEvents(EV, opts.handoverEventsPath, struct( ...
    'dtSeconds', opts.dtSeconds, 'simDurationS', simulatedTimeS, 'numUsers', numUsers, ...
    'pingPongMtsS', opts.pingPongMtsS, ...
    'pingPongMaxStay_s', max(1, ceil(opts.pingPongMtsS/opts.dtSeconds - 1e-9) - 1)*opts.dtSeconds, ...
    'hysteresisDb', opts.hysteresisDb, ...
    'timeToTriggerMs', opts.timeToTriggerMs, 'rngSeed', opts.rngSeed, ...
    'rlfQoutDb', opts.rlfQoutDb, 'rlfQinDb', opts.rlfQinDb, 'rlfT310Ms', opts.rlfT310Ms, ...
    'rlfN310', opts.rlfN310, 'rlfN311', opts.rlfN311, ...
    'policies', {hoLogPolicies}));

%% ------------------ Versioning ------------------
runParams = struct();
runParams.dtSeconds        = opts.dtSeconds;
runParams.ueSpeedKmh       = opts.ueSpeedKmh;
runParams.ueSpeed_mps      = ueSpeedMps;
runParams.stepDisplacement_m = stepM;
runParams.simulatedTime_s  = simulatedTimeS;
runParams.numSteps         = numSteps;
runParams.numUsers         = numUsers;
runParams.chunk_s          = opts.chunkS;
runParams.numRows          = totalRows;
runParams.datasetPath      = opts.datasetPath;
runParams.datasetBytes     = dir(opts.datasetPath).bytes;
runParams.datasetSha256    = fileSha256(opts.datasetPath);
runParams.handoverEventsPath   = opts.handoverEventsPath;
runParams.handoverEvents       = EV.n;
runParams.handoverEventsSha256 = fileSha256(opts.handoverEventsPath);
runParams.handoverProbesPath   = probesPath;
runParams.handoverProbes       = PR.n;
runParams.handoverProbesSha256 = fileSha256(probesPath);
runParams.datasetStride    = opts.datasetStride;
runParams.datasetSampling_s = opts.datasetStride*opts.dtSeconds;
runParams.durationRule     = 'one continuous run of simDurationS with numUsers UEs; results = mean over the run';
runParams.hysteresis_dB    = opts.hysteresisDb;
runParams.timeToTrigger_ms = opts.timeToTriggerMs;
runParams.pingPongMts_s    = opts.pingPongMtsS;
runParams.pingPongMaxStay_s = max(1, ceil(opts.pingPongMtsS/opts.dtSeconds - 1e-9) - 1)*opts.dtSeconds;
runParams.softLosState = opts.softLosState;
runParams.loadReportPeriod_ms = opts.loadReportPeriodMs;
runParams.trafficModel        = string(opts.trafficModel);
runParams.ftpPacketMbytes     = opts.ftpPacketMbytes;
runParams.ftpLambdaPerS       = opts.ftpLambdaPerS;
runParams.rlf = struct('Qout_dB', opts.rlfQoutDb, 'Qin_dB', opts.rlfQinDb, ...
    'T310_ms', opts.rlfT310Ms, 'N310', opts.rlfN310, 'N311', opts.rlfN311, ...
    'T310_steps', max(1, ceil(opts.rlfT310Ms/(opts.dtSeconds*1000))), ...
    'source', 'TR 36.839 V11.1.0 Table 5.2.1.3.1; procedure TS 38.331 §5.3.10');
runParams.timeToTrigger_steps = max(1, ceil(opts.timeToTriggerMs/(opts.dtSeconds*1000)));
runParams.measAveraging    = opts.measAveraging;
runParams.measNAvgTerrestrial = nAvgTerrCls;   % ανά κατηγορία ταχύτητας
runParams.measNAvgSatellite   = nAvgSatCls;
runParams.ueSpeedShare        = opts.ueSpeedShare;
runParams.l3FilterK        = opts.l3FilterK;
runParams.l3FilterAlphaAtX = ternary(opts.l3FilterK > 0, 2^(-opts.l3FilterK/4), 0);
runParams.l3FilterAlphaAtDt = l3Alpha;
runParams.measPeriod_ms    = opts.measPeriodMs;
runParams.mlGate           = mlGateInfo;
runParams.mlReportInterval_ms = opts.mlReportIntervalMs;
runParams.mlGateChecks     = gateChecksRun;
runParams.configuration    = [strjoin(policyNames, ', '), ternary(hasMlGate, ' + ML', '')];
runParams.policyMetrics    = strjoin(policyMetrics, ', ');
runParams.rngSeed          = opts.rngSeed;
runParams.rngScheme        = 'rng(rngSeed, twister) once at t = 0; the generator state is saved in every checkpoint';
runParams.checksRun        = checksRun;
runParams.userArea         = 'uniform over the cells of the sites (TR 38.901 Table 7.2-1); wrap-around keeps the UEs in the layout';
runParams.userMinDistBs_m  = userRMinM;
runParams.userMobility     = 'straight line at 3 km/h in a uniformly random direction (M.2412-0 §8.4); a new random direction when the next step would come closer than userMinDistBs_m to a site';
runParams.d2dRange_m       = [d2dMinM d2dMaxM];
runParams.ueHeight_m       = ueHeightM;
runParams.walker           = struct('T', opts.walkerT, 'P', opts.walkerP, 'F', opts.walkerF, ...
    'inclination_deg', inclDeg, 'altitude_m', satAltitude, ...
    'minMaxElevation_deg', minMaxElevDeg, ...
    'source', 'TR 38.821 §6.1.4.2 Option-1 (reference constellation); T/P/F = smallest T with a satellite >= 20 deg over the whole area for the whole run (computed by the study)');
runParams.omegaEarth_rads  = omegaEarth;
runParams.semiMajorAxis_m  = a;
runParams.satAltitude_m    = satAltitude;
runParams.orbitalPeriod_s  = orbitalPeriodS;
runParams.groundSpeed_mps  = groundSpeedMps;
runParams.scenarioType     = simParameters.PathLoss.Scenario;
runParams.bs_geo           = bs_geo;
runParams.bsRings          = opts.bsRings;
runParams.bsSectors        = opts.bsSectors;
runParams.cellSite         = simParameters.CellSite;
runParams.cellBoresight_deg = simParameters.CellBoresightDeg;
runParams.bsAntenna        = simParameters.BsAntenna;
runParams.bsIsd_m          = opts.bsIsdM;
runParams.satFreqReuse     = opts.satFreqReuse;
runParams.terrestrial      = struct('CarrierFrequency_Hz', simParameters.CarrierFrequency, ...
    'TxPower_dBm', simParameters.TxPower, 'AntennaGain_dBi', simParameters.AntennaGain, ...
    'NumAntennaElements', simParameters.NumAntennaElements, ...
    'EIRP_dBm', simParameters.EIRP, 'RxNoiseFigure_dB', simParameters.RxNoiseFigure, ...
    'RxAntTemperature_K', simParameters.RxAntTemperature, ...
    'NSizeGrid', simParameters.Carrier.NSizeGrid, ...
    'SubcarrierSpacing_kHz', simParameters.Carrier.SubcarrierSpacing);
runParams.terrestrial.Power = simParameters.Power;
runParams.satellite        = satParameters;
runParams.sources          = struct( ...
    'timeStep',   'L1->L3 measurement period 200 ms (TR 36.839 Table 5.3.2.1, TS 38.133 Table 9.2.5.2-1)', ...
    'duration',   'one continuous run of one orbital period (5801 s, 600 km) with 10 UEs per cell (ITU-R M.2412-0 §8.4 Table 5)', ...
    'ueMobility', 'ITU-R M.2412-0 §8.4 Table 5 b)/c) (3 km/h, uniformly random direction)', ...
    'validity',   'TR 38.901 §7.4.1 Table 7.4.1-1 (10 m - 5 km, h_UT 1.5-22.5 m)', ...
    'hysteresis', 'TS 38.331 §5.5.4.4 (Event A3) + §6.3.2 (Hysteresis, TimeToTrigger)', ...
    'pingPong',   'TR 36.839 Definition 5 (return to the source cell with time-of-stay < MTS = 1 s)', ...
    'measFilter', 'TS 38.331 §5.5.3.2 (Layer 3 filtering, F_n = (1-a)F_{n-1} + a M_n; NOTE 1 k=0; NOTE 2 logarithmic domain)', ...
    'measPeriod', 'TS 38.133 Table 9.2.5.2-1 (FR1 without DRX: >= 200 ms)', ...
    'measAvg',    'Clarke 1968, power autocorrelation J0(2*pi*fD*tau)^2 -> equivalent number of independent samples per step', ...
    'bsLayout',   'TR 38.901 §7.8 Table 7.8-1 (UMa: hexagonal layout, ISD 500 m, h_BS 25 m)', ...
    'satReuse',   'TR 38.821 §6.1.1.1 Table 6.1.1.1-5 (FRF Option 1 = 1 / Option 2 = 3, bandwidth per beam scaled by FRF) + Figure 6.1.1.1-2 (co-channel beams = interference)', ...
    'constellation', 'TR 38.821 §6.1.4.2 Option-1 (reference constellation), Walker-Delta at 600 km (Set-1 LEO-600)', ...
    'satChannel', ['TR 38.811 V15.4.0: LOS probability Table 6.6.1-1; PL = FSPL + SF + CL (eq. 6.6-1, 6.6-4), ' ...
                   'SF/CL Tables 6.6.2-1..3 (nearest reference elevation); gases §6.6.4 (ITU-R P.676 Annex 2); ' ...
                   'rain/clouds negligible below 6 GHz (§6.6.5); ionospheric scintillation 0 dB at latitudes 20-60 deg (§6.6.6.1.4); ' ...
                   'Rician K and SF/K correlation distances Tables 6.7.2-1a..8a; spatial consistency and soft LOS TR 38.901 §7.6.3'], ...
    'mlGate',     'TS 38.300 §9.2.3.2.1 step 3 (HO decision at the source gNB) + TR 37.817 §5.3 (AI/ML mobility optimisation) + Aggarwal et al. ICSigSys 2026 (prediction of unstable HOs); ping-pong label TR 36.839 Definition 5', ...
    'mlReport',   'TS 38.331 ReportConfigNR reportInterval (ms120, ms240, ...): the report repeats while the entering condition holds');

saveRunVersion('runSimulation', runParams, outFiles, opts.label);

if isfile(checkpointPath)
    delete(checkpointPath);
end

end


% =====================================================================
% Τοπικές συναρτήσεις
% =====================================================================

function nEff = effectiveSamplesClarke(fDopplerHz, tStepS)
% Ισοδύναμο πλήθος ανεξάρτητων δειγμάτων διαλείψεων σε T (Clarke 1968).
if ~isfinite(fDopplerHz) || fDopplerHz <= 0 || tStepS <= 0
    nEff = 1;
    return;
end
rho   = @(tau) besselj(0, 2*pi*fDopplerHz*tau).^2;
ratio = 2/tStepS^2 * integral(@(tau) (tStepS - tau).*rho(tau), 0, tStepS, ...
    'AbsTol', 1e-12, 'RelTol', 1e-9);
nEff = max(1, round(1/ratio));
end

function [evNum, evStr, gateChecks, evSeq] = logHandoverEvents(pols, prevDec, newDec, H, W, s, dtS, ...
    numUsers, kind)
% Ένα δείγμα ανά εντολή HO (kind "Attempt") ή ανά σημείο απόφασης της
% κατάστασης 2 (kind "Probe"), με χαρακτηριστικά τη στιγμή της απόφασης.
% Attempt, Outcome (TR 36.839 Ορ. 3): "HO", "HOF_T310", "HOF_TARGET".
% Probe, Outcome: η έκβαση της προσπάθειας (probeOutcome)· "OPEN" ως τότε.
evNum = zeros(0, numel(handoverEventNumNames()));
evStr = strings(0, 6);
evSeq = zeros(0, W, 4);
gateChecks = 0;
tNow  = (s-1)*dtS;
for pI = 1:numel(pols)
    pol = pols{pI};
    pN  = prevDec.(pol).Node;
    fld = char(kind);
    isAtt = newDec.(pol).(fld) ~= "";
    for u = find(isAtt)'
        f = pN(u);
        g = newDec.(pol).(fld)(u);
        if kind == "Probe"
            outcome = "OPEN";
            if newDec.(pol).Attempt(u) == g   % ML: εντολή στο ίδιο βήμα
                outcome = probeOutcome(newDec.(pol), u, g);
            end
        else
            switch newDec.(pol).Cause(u)
                case "HO",  outcome = "HO";
                case "HOF", outcome = "HOF_TARGET";
                otherwise,  outcome = "HOF_T310";
            end
        end
        fromSat = startsWith(f, "SAT");
        toSat   = startsWith(g, "SAT");
        if ~fromSat && ~toSat
            hoType = "TerrTerr";
        elseif fromSat && toSat
            hoType = "SatSat";
        else
            hoType = "TerrSat";
        end
        prevNode = prevDec.(pol).Prev(u);
        % Μετρήσεις στα t, t-1 s, t-2 s (Aggarwal et al.).
        lagStep = (W - 1)/2;
        mF = nan(1, 3);
        mT = nan(1, 3);
        for k = 1:3
            mF(k) = histMeas(H, W, s, (k-1)*lagStep, u, f);
            mT(k) = histMeas(H, W, s, (k-1)*lagStep, u, g);
        end
        ldNode = prevDec.(pol).LoadNode;
        ldRho  = prevDec.(pol).LoadRho;
        feat = handoverFeatures(struct('SinrFrom', mF, 'SinrTo', mT, ...
            'LagS', lagStep*dtS, 'NumUsers', numUsers, ...
            'ReturnToPrev', g == prevNode, 'StayFrom_s', (prevDec.(pol).Stay(u) + 1)*dtS, ...
            'ElevFrom', histElev(H, W, s, 0, u, f), 'ElevTo', histElev(H, W, s, 0, u, g), ...
            'DistFrom', bsDist(H, u, f), 'DistTo', bsDist(H, u, g), ...
            'LoadFrom', sum(ldRho(ldNode == f)), 'LoadTo', sum(ldRho(ldNode == g)), ...
            'UsersOnFrom', sum(pN == f), 'UsersOnTo', sum(pN == g)));
        % Ακολουθία των 2 s πριν από την απόφαση (παλαιότερο -> τρέχον βήμα).
        seq = nan(W, 4);
        for k = 1:W
            lag = W - k;
            seq(k,:) = [histMeas(H, W, s, lag, u, f), histMeas(H, W, s, lag, u, g), ...
                        histElev(H, W, s, lag, u, f), histElev(H, W, s, lag, u, g)];
        end
        % ML: ό,τι είδε το μοντέλο πρέπει να είναι ίδιο bit προς bit.
        if kind == "Probe" && isfield(newDec.(pol), 'GateFeat') && any(isfinite(newDec.(pol).GateFeat(u,:)))
            gf = newDec.(pol).GateFeat(u,:);
            if ~isequaln(gf, [feat, reshape(seq, 1, [])])
                error('runSimulation:GateFeatureMismatch', ...
                    ['Step %d, UE %d (%s): the features seen by the ML gate ' ...
                     'differ from the logged ones (max difference %g).'], ...
                    s, u, pol, max(abs(gf - [feat, reshape(seq, 1, [])]), [], 'omitnan'));
            end
            gateChecks = gateChecks + 1;
        end
        row = [s, tNow, u, feat];
        evNum(end+1,:) = row;                                     %#ok<AGROW>
        evStr(end+1,:) = [string(pol), f, g, prevNode, hoType, outcome]; %#ok<AGROW>
        evSeq(end+1,:,:) = reshape(seq, 1, W, 4);                       %#ok<AGROW>
    end
end
end

function names = handoverEventNumNames()
names = [{'Step','Time_s','UserID'}, handoverFeatures()];
end

function saveHandoverEvents(EV, path, meta)
% .mat (-v7), μία μεταβλητή ανά στήλη, για scipy.io.loadmat.
out = struct();
names = handoverEventNumNames();
for c = 1:numel(names)
    out.(names{c}) = EV.Num(:,c);
end
out.ReturnToPrev = logical(out.ReturnToPrev);
strNames = {'Policy','FromNode','ToNode','PrevNode','HoType','Outcome'};
for c = 1:numel(strNames)
    out.(strNames{c}) = cellstr(EV.Str(:,c));
end
out.TimeToRunEnd_s = EV.ToEnd;
% Ακολουθίες των 2 s πριν από κάθε εντολή (γραμμή = handover, στήλη = βήμα).
out.SeqSinrFrom = EV.Seq(:,:,1);
out.SeqSinrTo   = EV.Seq(:,:,2);
out.SeqElevFrom = EV.Seq(:,:,3);
out.SeqElevTo   = EV.Seq(:,:,4);
out.StayTo_s  = EV.Stay;
out.Censored  = EV.Cens;
out.NextNode  = cellstr(EV.Next);
out.NextCause = cellstr(EV.NextCause);
mf = fieldnames(meta);
for k = 1:numel(mf)
    out.(['Meta_' mf{k}]) = meta.(mf{k});
end
save(path, '-struct', 'out', '-v7');
end

function v = histMeas(H, W, s, lag, u, node)
% Φιλτραρισμένη μέτρηση του κόμβου lag βήματα πριν· NaN εκτός ιστορικού.
v = NaN;
if lag >= W || s - lag < 1
    return;
end
slot = mod(s - lag - 1, W) + 1;
[isSat, idx] = nodeIndex(node);
if isSat
    v = H.Sat(slot, u, idx);
else
    v = H.Bs(slot, u, idx);
end
end

function v = histElev(H, W, s, lag, u, node)
% Ανύψωση δορυφόρου lag βήματα πριν· NaN για σταθμό βάσης ή εκτός ιστορικού.
v = NaN;
[isSat, idx] = nodeIndex(node);
if ~isSat || lag >= W || s - lag < 1
    return;
end
v = H.Elev(mod(s - lag - 1, W) + 1, u, idx);
end

function v = bsDist(H, u, node)
% Απόσταση 3D από σταθμό βάσης στο τρέχον βήμα· NaN για δορυφόρο.
[isSat, idx] = nodeIndex(node);
if isSat
    v = NaN;
else
    v = H.Dist(u, idx);
end
end

function [isSat, idx] = nodeIndex(node)
isSat = startsWith(node, "SAT-");
if isSat
    idx = str2double(extractAfter(node, "SAT-"));
else
    idx = str2double(extractAfter(node, "BS"));
end
end

function tf = checkpointMatches(a, b)
% Ίδιες οι παράμετροι που καθορίζουν τα αποτελέσματα (όχι π.χ. το label).
keys = {'dtSeconds','ueSpeedKmh','ueSpeedShare','simDurationS','numUsers','walkerT','walkerP','walkerF', ...
        'chunkS','datasetStride','rngSeed','datasetPath', ...
        'hysteresisDb','timeToTriggerMs','l3FilterK','measPeriodMs','measAveraging', ...
        'pingPongMtsS','bsRings','bsIsdM','satFreqReuse','satChannelModel','ntnScenario', ...
        'handoverEventsPath','wrapAround','bsSectors', ...
        'rlfQoutDb','rlfQinDb','rlfT310Ms','rlfN310','rlfN311','softLosState','loadReportPeriodMs', ...
        'mlbMaxOffsetDb','snAddLoadThreshold','trafficModel','ftpPacketMbytes','ftpLambdaPerS', ...
        'mlGatePath','mlReportIntervalMs'};
tf = true;
for k = 1:numel(keys)
    if ~isfield(a,keys{k}) || ~isfield(b,keys{k}) || ~isequal(a.(keys{k}), b.(keys{k}))
        tf = false;
        return;
    end
end
end

function h = fileSha256(path)
% SHA-256 ενός αρχείου (δεκαεξαδικό).
try
    md = java.security.MessageDigest.getInstance('SHA-256');
    fid = fopen(path, 'r');
    if fid < 0
        h = '';
        return;
    end
    cleaner = onCleanup(@() fclose(fid));
    while true
        chunk = fread(fid, 1e7, '*uint8');
        if isempty(chunk)
            break;
        end
        md.update(chunk);
    end
    h = lower(reshape(dec2hex(typecast(md.digest(), 'uint8')).', 1, []));
catch
    h = systemSha256(path);   % MATLAB χωρίς JVM
end
end

function h = systemSha256(path)
h = '';
if ispc
    cmd = sprintf('certutil -hashfile "%s" SHA256', path);
elseif ismac
    cmd = sprintf('shasum -a 256 "%s"', path);
else
    cmd = sprintf('sha256sum "%s"', path);
end
[st, out] = system(cmd);
if st ~= 0
    return;
end
tok = regexp(strrep(out, ' ', ''), '[0-9a-fA-F]{64}', 'match', 'once');
if ~isempty(tok)
    h = lower(tok);
end
end

function s = ternary(cond, a, b)
if cond, s = a; else, s = b; end
end

function [G, info] = loadHandoverGate(path, reportSteps)
% Φόρτωση του LSTM· έλεγχος ίδιων πιθανοτήτων με την Python.
S = load(path);
if ~isfield(S, 'Wih')
    error('runSimulation:GateModel', '%s is not an LSTM model of train_handover_lstm.py.', path);
end
allNames = [handoverFeatures(), {'FromSat','ToSat'}];
[G, info] = loadLstmGate(S, path, reportSteps, allNames);
end

function validateUserState(user_geo, bsImageGeo, wgs84, ueHeightM, d2dMin, d2dMax, minDistBs, stepIdx)
% Έλεγχος χρηστών: ύψος, συντεταγμένες, πεδίο ισχύος (TR 38.901 Πίν. 7.4.1-1).
if any(user_geo(:,3) ~= ueHeightM)
    error('runSimulation:HeightDrift', ...
        'Step %d: UE height %.4f m instead of %.4f m.', ...
        stepIdx, max(abs(user_geo(:,3))), ueHeightM);
end
if ~all(isfinite(user_geo(:)))
    error('runSimulation:NonFiniteGeo', ...
        'Step %d: non-finite UE coordinate.', stepIdx);
end
if any(abs(user_geo(:,1)) > 90) || any(abs(user_geo(:,2)) > 180)
    error('runSimulation:GeoOutOfBounds', ...
        'Step %d: UE coordinate out of bounds.', stepIdx);
end

numUsers = size(user_geo,1);
% Απόσταση από το πλησιέστερο αντίγραφο κάθε σταθμού, όπως στο κανάλι.
imgLatRow = reshape(bsImageGeo(:,:,1), 1, []);
imgLonRow = reshape(bsImageGeo(:,:,2), 1, []);
nPts = numel(imgLatRow);
dAll = distance(repmat(user_geo(:,1), 1, nPts), repmat(user_geo(:,2), 1, nPts), ...
    repmat(imgLatRow, numUsers, 1), repmat(imgLonRow, numUsers, 1), wgs84);
d2dAll = min(reshape(dAll, numUsers, size(bsImageGeo,1), []), [], 3);
for u = 1:numUsers
    d2d = d2dAll(u,:)';
    % Ανοχή 1 mm: η κίνηση ελέγχεται στο επίπεδο, εδώ με γεωδαισιακή απόσταση.
    if min(d2d) < minDistBs - 1e-3
        error('runSimulation:TooCloseToBs', ...
            'Step %d, UE %d: %.2f m from a site (< %g m).', ...
            stepIdx, u, min(d2d), minDistBs);
    end
    if ~any(d2d >= d2dMin & d2d <= d2dMax)
        error('runSimulation:NoValidLink', ...
            ['Step %d, UE %d: no terrestrial link within ' ...
             '[%d, %d] m (min distance %.1f m, max %.1f m).'], ...
            stepIdx, u, d2dMin, d2dMax, min(d2d), max(d2d));
    end
end
end

function validateOutputs(typeVec, capacityVec, throughputVec, nodeLoadVec, sinrVec, hasSn, stepIdx)
% Συνέπεια εξόδων (outage / συνδεδεμένος). hasSn: ο χρήστης έχει SN (MR-DC).
isOut = typeVec == "Outage";
if any(isOut & (~isnan(capacityVec) | throughputVec ~= 0 | nodeLoadVec ~= 0))
    error('runSimulation:OutageInconsistent', ...
        'Step %d: UE without a usable link has non-zero capacity, throughput or load.', ...
        stepIdx);
end
if any(~isOut & (~isfinite(capacityVec) | capacityVec < 0))
    error('runSimulation:ServedInconsistent', ...
        'Step %d: connected UE without a finite non-negative capacity.', ...
        stepIdx);
end
if any(~isOut & sinrVec >= 10*log10(2^0.2344 - 1) & capacityVec <= 0)
    error('runSimulation:ServedInconsistent', ...
        'Step %d: UE above MCS 0 with zero capacity.', ...
        stepIdx);
end
if any(~isOut & nodeLoadVec < 1)
    error('runSimulation:LoadInconsistent', ...
        'Step %d: connected UE on a node with load < 1.', ...
        stepIdx);
end
% Ζεύξη MN χωρίς μέτρηση (T310 σε εξέλιξη): ρυθμός μόνο από τον SN· η μετάδοση στο
% SCG αναστέλλεται μόνο με τη δήλωση RLF του MCG (TS 38.331 §5.3.10.3).
if any(~isOut & isnan(sinrVec) & ~hasSn & capacityVec ~= 0)
    error('runSimulation:SinrInconsistent', ...
        'Step %d: UE without a modelled link has non-zero capacity.', ...
        stepIdx);
end
end

function [lat, lon, walkAz] = randUserAndHeading(centerGeo, bs_geo, ghost_geo, img_geo, wgs84, rDiskM, dMinM, walkM)
% Ομοιόμορφη θέση και κατεύθυνση· απόρριψη αν η διαδρομή πλησιάζει σταθμό < dMinM.
while true
    rM = rDiskM * sqrt(rand());
    az = 360 * rand();
    [lat, lon] = reckon(centerGeo(1), centerGeo(2), rM, az, wgs84);
    if min(distance(lat, lon, bs_geo(:,1), bs_geo(:,2), wgs84)) >= ...
            min(distance(lat, lon, ghost_geo(:,1), ghost_geo(:,2), wgs84))
        continue;
    end
    [dBs, azBs] = distance(lat, lon, img_geo(:,1), img_geo(:,2), wgs84);
    walkAz = 360 * rand();
    dir = [sind(walkAz) cosd(walkAz)];
    bsXY = dBs .* [sind(azBs) cosd(azBs)];
    along = min(max(bsXY * dir', 0), walkM);
    dPath = hypot(bsXY(:,1) - along*dir(1), bsXY(:,2) - along*dir(2));
    if min(dPath) >= dMinM
        return;
    end
end
end

function offsets = hexSiteOffsetsM(numRings, isdM)
% Θέσεις [ανατολικά βόρεια] (m) εξαγωνικού πλέγματος R δακτυλίων: 1 + 3R(R+1) σταθμοί.
offsets = zeros(0,2);
for q = -numRings:numRings
    for r = max(-numRings, -q-numRings):min(numRings, -q+numRings)
        offsets(end+1,:) = isdM * [q + r/2, r*sqrt(3)/2]; %#ok<AGROW>
    end
end
offsets = offsets * hexGridRotation()';
% Ο κεντρικός σταθμός πρώτος (BS1), οι υπόλοιποι κατά απόσταση και αζιμούθιο.
distRel = round(hypot(offsets(:,1), offsets(:,2)) / isdM * 1e6) / 1e6;
azDeg   = mod(round(atan2d(offsets(:,1), offsets(:,2)) * 1e6) / 1e6, 360);
[~, order] = sortrows([distRel azDeg]);
offsets = offsets(order,:);
end

function M = hexGridRotation()
% Στροφή 30° του πλέγματος: γείτονες στις 30°, 90°, ..., 330° (από ανατολή, αριστερόστροφα). Με τομείς
% 30°/150°/270° (TR 38.901 Πίν. 7.8-1) και ακτίνα κελιού ISD/3, τα εξαγωνικά κελιά των τριών τομέων έχουν
% κοινή κορυφή το site και καλύπτουν το επίπεδο χωρίς επικάλυψη· κάθε τομέας κοιτά προς γειτονικό site.
M = [cosd(30) -sind(30); sind(30) cosd(30)];
end

function printUserTable(numUsers, bestNodeVec, bestNodeTypeVec, bestDistanceVec, bestPathLossVec, ...
    bestSinrDbVec, capacityMbpsVec, bestElevationDegVec, nodePowerWattsVec, energyPerBitUJVec)
% Πίνακας χρηστών στη στιγμή μέγιστης ανύψωσης της διέλευσης αναφοράς.
userID = (1:numUsers)';
disp(table(userID, bestNodeVec, bestNodeTypeVec, bestDistanceVec, bestPathLossVec, ...
    bestSinrDbVec, capacityMbpsVec, bestElevationDegVec, nodePowerWattsVec, energyPerBitUJVec, ...
    'VariableNames', {'User','ServingNode','ServingType', ...
    'Distance_m','PathLoss_dB','SINR_dB','Capacity_Mbps','SatElevation_deg', ...
    'NodePower_W','EnergyPerBit_uJ'}));
end

function r = walkerEcef(W, tS)
% Θέσεις ECEF όλων των δορυφόρων (κυκλικές τροχιές) τη στιγμή tS [m].
u  = W.U0 + W.N*tS;
O  = W.Raan - W.We*tS;           % ΟΑΑΔ ως προς τη στρεφόμενη Γη
cu = cos(u); su = sin(u); cO = cos(O); sO = sin(O);
ci = cos(W.Incl); si = sin(W.Incl);
r = W.A * [cO.*cu - sO.*su*ci, sO.*cu + cO.*su*ci, su*si];
end

function el = satElevationDeg(r, originEcef, upVec)
% Ανύψωση (μοίρες) κάθε γραμμής του r από το σημείο originEcef (γεωδαιτική κατακόρυφος upVec).
d  = r - originEcef;
el = asind((d * upVec') ./ vecnorm(d, 2, 2));
end

function p = wrapToCell(p, L)
% Θέση στο κεντρικό αντίγραφο: κελί Voronoi του πλέγματος του wrap-around.
for it = 1:3
    dk = (p(1) - L(:,1)).^2 + (p(2) - L(:,2)).^2;
    [m, k] = min(dk);
    if m < p(1)^2 + p(2)^2
        p = p - L(k,:);
    else
        return;
    end
end
end

function [xy, az] = moveUsers(xy, az, stepM, L, siteImgXY, dMinM)
% stepM: μετακίνηση ανά βήμα ανά χρήστη (m). Ευθεία κίνηση (M.2412-0 §8.4)· νέα τυχαία κατεύθυνση αν το επόμενο βήμα
% φέρνει τον χρήστη πιο κοντά από dMinM σε σταθμό (TR 38.901 Πίν. 7.2-1).
for u = 1:size(xy,1)
    while true
        p = wrapToCell(xy(u,:) + stepM(u)*[sind(az(u)) cosd(az(u))], L);
        if min(hypot(siteImgXY(:,1) - p(1), siteImgXY(:,2) - p(2))) >= dMinM
            xy(u,:) = p;
            break;
        end
        az(u) = 360*rand();
    end
end
end

function EV = newEventStore(nNum, W)
cap = 100000;
EV = struct('n', 0, 'Num', zeros(cap, nNum), 'Str', strings(cap, 6), 'Seq', nan(cap, W, 4), ...
    'Stay', nan(cap,1), 'Cens', false(cap,1), 'Next', strings(cap,1), 'NextCause', strings(cap,1));
end

function [EV, openEv] = addHandoverEvents(EV, openEv, evNum, evStr, evSeq, s)
% Νέες εντολές HO του βήματος· όσες εκτελέστηκαν περιμένουν την έκβασή τους.
k = size(evNum,1);
if k == 0
    return;
end
while EV.n + k > size(EV.Num,1)
    cap = size(EV.Num,1);
    EV.Num       = [EV.Num; zeros(cap, size(EV.Num,2))];
    EV.Str       = [EV.Str; strings(cap, 6)];
    EV.Seq       = [EV.Seq; nan(cap, size(EV.Seq,2), 4)];
    EV.Stay      = [EV.Stay; nan(cap,1)];
    EV.Cens      = [EV.Cens; false(cap,1)];
    EV.Next      = [EV.Next; strings(cap,1)];
    EV.NextCause = [EV.NextCause; strings(cap,1)];
end
rows = EV.n + (1:k)';
EV.Num(rows,:) = evNum;
EV.Str(rows,:) = evStr;
EV.Seq(rows,:,:) = evSeq;
EV.n = EV.n + k;
isHo = evStr(:,6) == "HO";
for i = find(isHo)'
    pol = char(evStr(i,1));
    O = openEv.(pol);
    O.Row(end+1,1)  = rows(i);
    O.User(end+1,1) = evNum(i,3);
    O.To(end+1,1)   = evStr(i,3);
    O.Step(end+1,1) = s;
    openEv.(pol) = O;
end
end

function [EV, openEv] = closeHandoverEvents(EV, openEv, pols, dec, s, dtS)
% Τι ακολούθησε κάθε HO (μόνο για την ετικέτα): StayTo_s, NextNode ("None" =
% outage), NextCause. Ping-pong: TR 36.839 Ορ. 5.
for pI = 1:numel(pols)
    pol = pols{pI};
    O = openEv.(pol);
    if isempty(O.Row)
        continue;
    end
    node = dec.(pol).Node(O.User);
    cau  = dec.(pol).Cause(O.User);
    done = node ~= O.To | cau == "RLF" | cau == "HOF";
    if ~any(done)
        continue;
    end
    r = O.Row(done);
    EV.Stay(r)      = (s - O.Step(done))*dtS;
    EV.Next(r)      = node(done);
    EV.NextCause(r) = cau(done);
    O.Row = O.Row(~done); O.User = O.User(~done); O.To = O.To(~done); O.Step = O.Step(~done);
    openEv.(pol) = O;
end
end

function [PR, openPr] = addProbeEvents(PR, openPr, evNum, evStr, evSeq, s)
% Νέα σημεία απόφασης· όσα δεν έκλεισαν στο ίδιο βήμα περιμένουν την έκβαση.
k = size(evNum,1);
if k == 0
    return;
end
isOpen = evStr(:,6) == "OPEN";
evStr(isOpen,6) = "HO";   % το addHandoverEvents ανοίγει μόνο όσα έχουν "HO"
[PR, openPr] = addHandoverEvents(PR, openPr, evNum, evStr, evSeq, s);
rows = PR.n - k + (1:k)';
PR.Str(rows(isOpen),6) = "OPEN";
end

function [PR, openPr] = closeProbeEvents(PR, openPr, pols, dec)
% Έκβαση της προσπάθειας κάθε ανοιχτού σημείου απόφασης (probeOutcome).
for pI = 1:numel(pols)
    pol = pols{pI};
    O = openPr.(pol);
    if isempty(O.Row)
        continue;
    end
    done = false(size(O.Row));
    for i = 1:numel(O.Row)
        % Σημείο απόφασης προηγούμενου βήματος: ποτέ "_EARLY" (το ML αποφασίζει στο
        % σημείο του βήματος της εντολής, που καταγράφεται στο logHandoverEvents).
        o = probeOutcome(dec.(pol), O.User(i), O.To(i), false);
        if o ~= ""
            PR.Str(O.Row(i),6) = o;
            done(i) = true;
        end
    end
    O.Row = O.Row(~done); O.User = O.User(~done); O.To = O.To(~done); O.Step = O.Step(~done);
    openPr.(pol) = O;
end
end

function o = probeOutcome(dec, u, g, sameStep)
% Έκβαση της προσπάθειας HO προς g (κατάσταση 2, TR 36.839 Ορ. 3) στο βήμα:
%   "FAIL_RLF"     RLF στην κατάσταση 2
%   "FAIL_T310"    εντολή HO με τον T310 να τρέχει (κριτήριο 1)
%   "FAIL_TARGET"  ο στόχος κάτω από Qout (κατάσταση 3)
%   "HO"           επιτυχές HO προς g
%   "CANCEL"       η συνθήκη A3 προς g έπαψε (ή άλλαξε ο υποψήφιος)
%   ""             ακόμα ανοιχτή
% "_EARLY": η εντολή δόθηκε νωρίτερα από το ML (σημείο απόφασης και εντολή στο ίδιο βήμα)·
% sameStep = false για σημείο απόφασης προηγούμενου βήματος (ποτέ "_EARLY").
if nargin < 4
    sameStep = true;
end
o = "";
early = sameStep && dec.Probe(u) == g && dec.Attempt(u) == g;
if dec.HoFail(u) && dec.Cause(u) == "RLF"
    o = "FAIL_RLF";
elseif dec.HoFail(u) && dec.Attempt(u) == g
    if dec.Cause(u) == "HOF"
        o = "FAIL_TARGET";
    else
        o = "FAIL_T310";
    end
elseif dec.Cause(u) == "HO" && dec.Attempt(u) == g
    o = "HO";
elseif dec.Pending(u) ~= g
    o = "CANCEL";
end
if early && o ~= ""
    o = o + "_EARLY";
end
end

function EV = finishOpenEvents(EV, openEv, numSteps, dtS)
% HO χωρίς αλλαγή ως το τέλος της εκτέλεσης: λογοκριμένα (Censored).
fn = fieldnames(openEv);
for k = 1:numel(fn)
    O = openEv.(fn{k});
    EV.Stay(O.Row) = (numSteps - O.Step + 1)*dtS;
    EV.Cens(O.Row) = true;
end
n = EV.n;
EV.Num = EV.Num(1:n,:); EV.Str = EV.Str(1:n,:); EV.Seq = EV.Seq(1:n,:,:); EV.Stay = EV.Stay(1:n);
EV.Cens = EV.Cens(1:n); EV.Next = EV.Next(1:n); EV.NextCause = EV.NextCause(1:n);
EV.ToEnd = (numSteps - EV.Num(:,1))*dtS;
end

function [X, metrics] = addDerivedMetrics(X, metrics)
% Λόγοι ως λόγος μέσων (αποφεύγει το 0/0)· HOF: TR 36.839 Ορ. 4.
get = @(name) X(:,:,find(strcmp(metrics, name), 1));
specEff = get('TotalRate_Mbps') ./ get('Spectrum_MHz');
ppFrac  = get('PingPongRate_perUserMin') ./ get('HoRate_perUserMin');
hof     = get('HoFailRate_perUserMin');
hofFrac = hof ./ (hof + get('HoRate_perUserMin'));
specEff(~isfinite(specEff)) = NaN;
ppFrac(~isfinite(ppFrac))   = NaN;
hofFrac(~isfinite(hofFrac)) = NaN;
X = cat(3, X, specEff, ppFrac, hofFrac);
metrics = [metrics, {'SpectralEff_bpsHz','PingPongFrac','HoFailFrac'}];
end

function T = buildRunTable(numBuf, strBuf)
% Γραμμές του dataset από numBuf/strBuf.
T = table(numBuf(:,1), numBuf(:,2), numBuf(:,3), numBuf(:,4), ...
    numBuf(:,5), numBuf(:,6), numBuf(:,7), ...
    strBuf(:,1), strBuf(:,2), ...
    numBuf(:,8), numBuf(:,9), numBuf(:,10), numBuf(:,11), numBuf(:,12), ...
    numBuf(:,13), numBuf(:,14), numBuf(:,15), numBuf(:,16), ...
    strBuf(:,3), strBuf(:,4), strBuf(:,5), strBuf(:,6), ...
    numBuf(:,17), ...
    numBuf(:,18), numBuf(:,19), numBuf(:,20), ...
    numBuf(:,21), numBuf(:,22), numBuf(:,23), numBuf(:,24), ...
    'VariableNames', {'Step','Time_s','UserID','NumUsers', ...
    'UserLat','UserLon','WalkAzimuth_deg', ...
    'ServingNode','ServingType','Distance_m','PathLoss_dB', ...
    'SINR_dB','Capacity_Mbps','SatElevation_deg', ...
    'NodePower_W','EnergyPerBit_uJ','NodeLoad', ...
    'Throughput_Mbps','ServiceState','BsUnavailReason','SatUnavailReason', ...
    'LinkState','Interruption_ms', ...
    'CandBS_SINR_dB','CandBS_Distance_m','CandBS_PathLoss_dB', ...
    'CandSat_SINR_dB','CandSat_Elevation_deg','CandSat_SlantRange_m','CandSat_PathLoss_dB'});
end

function [G, info] = loadLstmGate(S, path, reportSteps, allNames)
% LSTM του Model/train_handover_lstm.py: βάρη, τυποποίηση, έλεγχος στα δείγματα ελέγχου.
statNames = cellstr(S.StaticNames);
[ok, statIdx] = ismember(strtrim(statNames), allNames);
if ~all(ok)
    error('runSimulation:GateFeatures', ...
        'Model %s requires features that the simulation does not provide: %s', ...
        path, strjoin(statNames(~ok), ', '));
end
M = struct('Wih', double(S.Wih), 'Whh', double(S.Whh), 'Bih', double(S.Bih(:)), ...
    'Bhh', double(S.Bhh(:)), 'W1', double(S.W1), 'B1', double(S.B1(:)), ...
    'W2', double(S.W2), 'B2', double(S.B2), 'SeqMu', double(S.SeqMu(:)'), ...
    'SeqSd', double(S.SeqSd(:)'), 'StatMu', double(S.StatMu(:)'), ...
    'StatSd', double(S.StatSd(:)'), 'Hidden', double(S.Hidden));
testSeq  = double(S.TestSeq);
testStat = double(S.TestStat);
testP    = double(S.TestP(:));
pM = zeros(size(testP));
for i = 1:numel(testP)
    pM(i) = handoverLstmPredict(M, reshape(testSeq(i,:,:), size(testSeq,2), size(testSeq,3)), testStat(i,:));
end
maxErr = max(abs(pM - testP));
% Το PyTorch υπολογίζει σε float32, η MATLAB σε double.
if ~(maxErr <= 1e-4)
    error('runSimulation:GatePredict', ...
        ['handoverLstmPredict differs from PyTorch on the self-test samples of %s ' ...
         '(max difference %g).'], path, maxErr);
end
G = struct('Type', 'lstm', 'Model', M, 'Threshold', double(S.Threshold_p), ...
    'StatIdx', statIdx(:)', 'ReportSteps', reportSteps);
info = struct('Path', path, 'Sha256', fileSha256(path), 'Type', 'LSTM', ...
    'Threshold', G.Threshold, 'Hidden', M.Hidden, ...
    'Features', strjoin(statNames, ', '), 'ReportSteps', reportSteps, ...
    'SelfTestSamples', numel(testP), 'SelfTestMaxErr', maxErr);
fprintf('  ML handover gate: %s\n', path);
fprintf('    LSTM, hidden %d, %d static features, threshold %.3f, reportInterval %d steps\n', ...
    M.Hidden, numel(statIdx), G.Threshold, reportSteps);
fprintf('    same probabilities as PyTorch on %d self-test samples (max difference %.1e)\n', ...
    numel(testP), maxErr);
end
