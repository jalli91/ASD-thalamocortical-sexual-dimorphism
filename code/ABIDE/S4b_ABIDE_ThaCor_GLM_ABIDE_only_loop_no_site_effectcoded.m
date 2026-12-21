%  ABIDE_ThaCor_GLM_ABIDE_loop_no_site_effectcoded.m
%
%  ABIDE-ONLY version of ABIDE_ThaCor_GLM_NTUH_loop_no_site_effectcoded.m:
%  identical except that it reads use_profile_ABIDE_matched*.xlsx instead of
%  use_profile_ABIDE+fullNTUH_matched*.xlsx and writes ABIDE_ThaCor_nosite_effectcoded<suffix>.xlsx.
%
%  Thalamo-cortical FC group comparison in the ABIDE-only matched
%  samples (one run per use_profile_ABIDE_matched*.xlsx) with an
%  EFFECT-CODED sex x group GLM, no site covariates.
%
%  Derived from ABIDE_ThaCor_GLM_NTUH_loop_no_site.m (left untouched so old
%  and new results can be compared).  GLM coding and simple-effect
%  contrasts follow NTUH_Code/CYL_FC_difference_GLM_fitlm_effectcoded_validate.m.
%
%  FAST VERSION: identical to ABIDE_ThaCor_GLM_ABIDE_loop_no_site_effectcoded_validate.m
%  except that the validation section (old dummy vs new effect coding, refit
%  of every ROI pair, ~5 min per profile) is removed.  Results and the
%  Excel output (same file name) are identical; run the _validate version
%  when the data or the model change.
%
%  WHY THIS SCRIPT EXISTS
%  ----------------------
%  The original model, per ROI pair,
%        FC ~ age + meanFD + sex + group + sex*group
%  used 0/1 dummy codes (sex: male 1 / female 0; group: ASD 1 / control 0).
%  With the sex*group product in the model, the "group" coefficient is the
%  ASD-vs-control difference at sex = 0 (FEMALES only), a simple effect, not
%  the group main effect; likewise "sex" is the male-vs-female difference in
%  controls only.  The interaction coefficient is unaffected by the coding.
%
%  Here sex and group are effect coded (+0.5 / -0.5), so Group_c and Sex_c
%  are main effects (averaged over the other factor with equal cell
%  weights), the interaction keeps its meaning, and the sex-specific
%  (simple) group effects are obtained from the same full model via linear
%  contrasts.  The _validate version of this script proves, for every ROI
%  pair, that the old and new models are the same model re-parameterised.
%
%  OTHER CHANGES vs ABIDE_ThaCor_GLM_NTUH_loop_no_site.m
%    * ROI matrices: NTUH CONN outputs are 171 x 172 (164 atlas ROIs + 7
%      Yeo2011 networks), ABIDE outputs 164 x 167 (164 atlas ROIs + Grey
%      Matter / QC targets).  The old script padded the ABIDE matrices with
%      NaN to 171 x 172, so rows/cols 165+ mixed different targets.  Here the
%      matrices are cropped to the ROIs that are IDENTICAL (by name, atlas
%      prefix such as "HO_atlas." / "Default_atlas." ignored) for every
%      subject, so no NaN padding is ever fed to fitlm.  All ROIs used below
%      (thalamus, soma, auditory, visual, insula) lie inside this common set.
%    * Covariates read by column name; sex/group mapped to labels once and
%      cross-checked against the folder prefix (m/f, a/c) and, if present,
%      the is_ASD / is_Female columns.
%    * CONN session chosen from the profile's Session column (was: session 1
%      whenever it existed).
%    * Subjects without a CONN result raise an error by default (the matched
%      design would otherwise silently change); set ALLOW_MISSING = true to
%      drop them with a warning as before.
%    * fitlm must never drop observations (checked per ROI pair).
%    * Design matrix without the 14 all-zero columns of the old script; with
%      them fitlm computed p values with df = N - 20 instead of N - 6
%      (beta / CI unaffected; checked in the _validate version).
%    * NTUH / ABIDE cell counts taken from the Site column (the old counts
%      used empty site-dummy columns and therefore counted everybody).
%    * Output file suffix parsed with a regexp (the old fixed-length cut gave
%      names such as "..._nositeched_AM_3_0.1_y.xlsx").
%
%  OUTPUTS per profile (each cell of every FC_test* array = [beta, 95% CI
%  half-width, p], diagonal = NaN; same format as before -> sub_extract)
%    FC_test                 group main effect (ASD - control)    full model
%    FC_test_sex             sex main effect (male - female)      full model
%    FC_test_interact        sex x group interaction              full model
%    FC_test_simple_female   ASD - control within females         full model, contrast
%    FC_test_simple_male     ASD - control within males           full model, contrast
%    FC_test_female          ASD - control, female-only model     FC ~ Age + MeanFD + Group
%    FC_test_male            ASD - control, male-only model       FC ~ Age + MeanFD + Group
%  Excel workbook GLM_results/ABIDE_ThaCor_nosite_effectcoded<suffix>.xlsx
%  (sheets All / Female / Male) with BH-FDR q values.

clear all
close all

%% ------------------------------------------------------------------------
%  Settings
%  ------------------------------------------------------------------------
rootDir     = '/Volumes/Milk/CYL/ASD_ThaCor/ABIDE';
dataDir     = fullfile(rootDir, 'ImageFiles');
profile_dir = fullfile(rootDir, 'Processed_matched_files');
output_dir  = fullfile(rootDir, 'GLM_results');
funcDir     = fullfile(rootDir, 'Code', 'NTUH_Code', 'Function_code');   % sub_extract.m
PROFILE_PATTERN = 'use_profile_ABIDE_matched*.xlsx';
PROFILE_SHEET   = 'matched_all';
OUTPUT_PREFIX   = 'ABIDE_ThaCor_nosite_effectcoded';

% Relative path of the CONN first-level ROI-to-ROI result inside each subject folder
RESULT_REL = fullfile('results', 'firstlevel', 'SBC_01', 'resultsROI_Subject001_Condition001.mat');

% false: a profile subject without CONN result is an error.
% true : drop it with a warning (behaviour of the old script).
ALLOW_MISSING = false;

% Two different sub_extract.m exist (NTUH: 5 inputs; this copy: 6 inputs
% with a leading title string).  The wrapper call_sub_extract handles both.
addpath(funcDir, '-begin');
if isempty(which('sub_extract'))
    error('sub_extract.m not found (expected in %s).', funcDir);
end
if isempty(which('fdr_BH'))
    error(['fdr_BH.m (Multiple Testing Toolbox add-on) is not on the MATLAB path; ' ...
           'sub_extract needs it for its FDR column.']);
end
fprintf('sub_extract: %s (%d inputs)\n', which('sub_extract'), nargin('sub_extract'));

%% ------------------------------------------------------------------------
%  0a. Find all matched profile Excel files
%  ------------------------------------------------------------------------
profile_hits = dir(fullfile(profile_dir, PROFILE_PATTERN));
if isempty(profile_hits)
    error('No %s found in %s', PROFILE_PATTERN, profile_dir);
end
fprintf('Found %d profile file(s) to process.\n\n', numel(profile_hits));

%% ------------------------------------------------------------------------
%  0b. Index CONN results ONCE (covers all available subjects)
%  ------------------------------------------------------------------------
%  Subject folders are <sex><group><ID>_session_<n> (e.g. ma0050952_session_1)
%  in <site>/batch_output/.  One row per folder with a result file; the
%  session is chosen per profile from its Session column.
inst_dirs = [dir(fullfile(dataDir, 'ABIDEI-*')); ...
             dir(fullfile(dataDir, 'ABIDEII-*')); ...
             dir(fullfile(dataDir, 'NTU*'))];
inst_dirs = inst_dirs([inst_dirs.isdir]);

idxID = []; idxSess = []; idxSex = strings(0, 1); idxGrp = strings(0, 1);
idxSite = strings(0, 1); idxFile = strings(0, 1);
for k = 1:numel(inst_dirs)
    batch_dir = fullfile(dataDir, inst_dirs(k).name, 'batch_output');
    if ~exist(batch_dir, 'dir'), continue; end
    entries = dir(batch_dir);
    entries = entries([entries.isdir]);
    for e = 1:numel(entries)
        tok = regexp(entries(e).name, '^([mf])([ac])(\d+)_session_(\d+)$', 'tokens', 'once');
        if isempty(tok), continue; end
        f = fullfile(batch_dir, entries(e).name, RESULT_REL);
        if ~isfile(f), continue; end
        idxID(end+1, 1)   = str2double(tok{3});                         %#ok<SAGROW>
        idxSess(end+1, 1) = str2double(tok{4});                         %#ok<SAGROW>
        idxSex(end+1, 1)  = ternary(tok{1} == 'm', "M", "F");           %#ok<SAGROW>
        idxGrp(end+1, 1)  = ternary(tok{2} == 'a', "ASD", "CTRL");      %#ok<SAGROW>
        idxSite(end+1, 1) = string(inst_dirs(k).name);                  %#ok<SAGROW>
        idxFile(end+1, 1) = string(f);                                  %#ok<SAGROW>
    end
end
ConnIdx = table(idxID, idxSess, idxSex, idxGrp, idxSite, idxFile, ...
                'VariableNames', {'ID', 'Session', 'Sex', 'Group', 'SiteDir', 'File'});
clear idx*
% The same numeric ID in two site folders would make the lookup ambiguous
[uIDs, ~, ic] = unique(ConnIdx.ID);
for u = find(accumarray(ic, 1) > 1)'
    if numel(unique(ConnIdx.SiteDir(ic == u))) > 1
        error('Numeric ID %d occurs in several site folders: %s', uIDs(u), ...
              strjoin(unique(ConnIdx.SiteDir(ic == u)), ', '));
    end
end
fprintf('CONN results indexed: %d folders, %d subjects.\n\n', height(ConnIdx), numel(uIDs));

%% ========================================================================
%  Main loop over profile files
%  ========================================================================
for pf = 1:numel(profile_hits)

close all   % sub_extract opens one heatmap per call; keep only the current profile's
fprintf('========== Profile %d/%d: %s ==========\n', pf, numel(profile_hits), profile_hits(pf).name);
profile_file = fullfile(profile_dir, profile_hits(pf).name);
[~, fname, ~] = fileparts(profile_hits(pf).name);         % e.g. use_profile_ABIDE_matched_AM_3_0.1_y
match_suffix  = regexp(fname, '_matched(.*)$', 'tokens', 'once');
if isempty(match_suffix), error('Cannot parse match suffix from %s', fname); end
match_suffix  = match_suffix{1};                          % e.g. _AM_3_0.1_y

%% ------------------------------------------------------------------------
%  1. Covariates: read by column NAME
%  ------------------------------------------------------------------------
%  Sheet 'matched_all': Sex = Male 1 / Female 0; GROUP = ASD 1 / Control 0
Prof = readtable(profile_file, 'Sheet', PROFILE_SHEET, 'VariableNamingRule', 'preserve');
needCols = {'Site', 'ID', 'Sex', 'GROUP', 'Age', 'MeanFD'};
missingCols = setdiff(needCols, Prof.Properties.VariableNames);
if ~isempty(missingCols)
    error('Profile %s is missing column(s): %s', profile_file, strjoin(missingCols, ', '));
end

if isnumeric(Prof.ID)
    profID = double(Prof.ID);
else
    profID = str2double(regexprep(cellstr(string(Prof.ID)), ['[''"\s' char(160) ']'], ''));
end
if any(isnan(profID))
    error('Unparseable ID in rows: %s', mat2str(find(isnan(profID))'));
end
if numel(unique(profID)) ~= numel(profID)
    error('Duplicated ID(s) in profile: %s', mat2str(unique(profID(histcounts_dup(profID)))'));
end
profSite = string(Prof.Site);
profAge  = double(Prof.Age);
profFD   = double(Prof.MeanFD);
if any(isnan(profAge)) || any(isnan(profFD))
    error('Missing Age/MeanFD for ID(s): %s', mat2str(profID(isnan(profAge) | isnan(profFD))'));
end
if ismember('Session', Prof.Properties.VariableNames)
    profSess = double(Prof.Session);
else
    profSess = nan(height(Prof), 1);
end

% Sex and group -> explicit LABELS (numeric codes mapped here once)
rawSex = double(Prof.Sex);
profSex = strings(height(Prof), 1);
profSex(rawSex == 1) = "M";
profSex(rawSex == 0) = "F";
rawGrp = double(Prof.GROUP);
profGrp = strings(height(Prof), 1);
profGrp(rawGrp == 1) = "ASD";
profGrp(rawGrp == 0) = "CTRL";
if any(profSex == "") || any(profGrp == "")
    error('Unexpected Sex/GROUP code for ID(s): %s', mat2str(profID(profSex == "" | profGrp == "")'));
end
% Redundant indicator columns, if present, must agree
if ismember('is_ASD', Prof.Properties.VariableNames) && ~isequal(double(Prof.is_ASD), rawGrp)
    error('is_ASD disagrees with GROUP in %s', profile_hits(pf).name);
end
if ismember('is_Female', Prof.Properties.VariableNames) && ~isequal(double(Prof.is_Female), 1 - rawSex)
    error('is_Female disagrees with Sex in %s', profile_hits(pf).name);
end

%% ------------------------------------------------------------------------
%  2. Match each profile row to its CONN result
%  ------------------------------------------------------------------------
resFile = strings(height(Prof), 1);
for s = 1:height(Prof)
    hit = ConnIdx(ConnIdx.ID == profID(s), :);
    if isempty(hit), continue; end
    if ~isnan(profSess(s))
        hit = hit(hit.Session == profSess(s), :);
        if isempty(hit)
            error('ID %d: CONN result for profile Session %d not found.', profID(s), profSess(s));
        end
    else
        hit = sortrows(hit, 'Session');   % no Session column: lowest session
        hit = hit(1, :);
    end
    if hit.Sex ~= profSex(s) || hit.Group ~= profGrp(s)
        error('ID %d: folder prefix (%s/%s) disagrees with profile Sex/GROUP (%s/%s).', ...
              profID(s), hit.Sex, hit.Group, profSex(s), profGrp(s));
    end
    resFile(s) = hit.File;
end
isMissing = resFile == "";
if any(isMissing)
    msg = sprintf('No CONN result for %d subject(s): %s', sum(isMissing), mat2str(profID(isMissing)'));
    if ~ALLOW_MISSING, error('%s (set ALLOW_MISSING = true to drop them)', msg); end
    warning('%s -- dropped.', msg);
end

keep = ~isMissing;
Subj = table(profID(keep), profSite(keep), profAge(keep), profFD(keep), ...
             profSex(keep), profGrp(keep), resFile(keep), ...
             'VariableNames', {'ID', 'Site', 'Age', 'MeanFD', 'Sex', 'Group', 'File'});
N = height(Subj);
isNTUH = Subj.Site == "NTUH";
fprintf('N = %d (NTUH %d, ABIDE %d)\n', N, sum(isNTUH), sum(~isNTUH));
fprintf('  %-6s %6s %6s %6s %6s\n', '', 'M-ASD', 'M-Ctrl', 'F-ASD', 'F-Ctrl');
cohorts = {'All', true(N, 1); 'NTUH', isNTUH; 'ABIDE', ~isNTUH};
for c = 1:size(cohorts, 1)
    w = cohorts{c, 2};
    fprintf('  %-6s %6d %6d %6d %6d\n', cohorts{c, 1}, ...
            sum(w & Subj.Sex == "M" & Subj.Group == "ASD"), sum(w & Subj.Sex == "M" & Subj.Group == "CTRL"), ...
            sum(w & Subj.Sex == "F" & Subj.Group == "ASD"), sum(w & Subj.Sex == "F" & Subj.Group == "CTRL"));
end
cellCounts = [sum(Subj.Sex == "M" & Subj.Group == "ASD"), sum(Subj.Sex == "M" & Subj.Group == "CTRL"), ...
              sum(Subj.Sex == "F" & Subj.Group == "ASD"), sum(Subj.Sex == "F" & Subj.Group == "CTRL")];
if any(cellCounts < 2)
    error('A sex x group cell has fewer than 2 subjects; the GLM is not estimable.');
end

%% ------------------------------------------------------------------------
%  3. Load the Fisher-z FC matrices, crop to the ROIs common to all subjects
%  ------------------------------------------------------------------------
Zs = cell(N, 1); rowNames = cell(N, 1); colNames = cell(N, 1);
for s = 1:N
    L = load(Subj.File(s), 'Z', 'names', 'names2');
    Zs{s} = L.Z;
    rowNames{s} = strip_atlas(L.names);
    colNames{s} = strip_atlas(L.names2);
    if s == 1, names = L.names; end    % original names (ROI search below uses them)
end
% Longest leading run of ROIs whose names agree with subject 1 for EVERY subject
nRow = min(cellfun(@numel, rowNames));
nCol = min(cellfun(@numel, colNames));
for s = 2:N
    nRow = min(nRow, common_prefix_len(rowNames{1}, rowNames{s}));
    nCol = min(nCol, common_prefix_len(colNames{1}, colNames{s}));
end
nCommon = min(nRow, nCol);
if ~isequal(rowNames{1}(1:nCommon), colNames{1}(1:nCommon))
    error('Source and target ROI lists differ within the common block.');
end
zSize = cell2mat(cellfun(@size, Zs, 'UniformOutput', false));
fprintf('Z sizes: %s -> cropped to the %d ROIs shared by all subjects\n', ...
        strjoin(unique(compose('%dx%d', zSize(:, 1), zSize(:, 2))), ', '), nCommon);
FC_All = nan(nCommon, nCommon, N);
for s = 1:N
    FC_All(:, :, s) = Zs{s}(1:nCommon, 1:nCommon);
end
names = names(1:nCommon);
clear Zs L rowNames colNames
[dim1, dim2, ~] = size(FC_All);
offDiag = ~eye(dim1);
nanPairs = any(isnan(FC_All), 3) & offDiag;
if any(nanPairs(:))
    [r, c] = find(nanPairs, 1);
    error('NaN FC values in %d ROI pair(s), e.g. (%d,%d).', nnz(nanPairs), r, c);
end

%% ------------------------------------------------------------------------
%  4. Effect coding (see CYL_FC_difference_GLM_fitlm_effectcoded_validate.m)
%  ------------------------------------------------------------------------
%  Sex_c   = +0.5 male,  -0.5 female
%  Group_c = +0.5 ASD,   -0.5 control
%  Full model:  FC = b0 + bA*Age + bF*MeanFD + bS*Sex_c + bG*Group_c + bI*Sex_c*Group_c
%      bG = [(F-ASD - F-Ctrl) + (M-ASD - M-Ctrl)] / 2   group MAIN effect
%      bS = [(M-Ctrl - F-Ctrl) + (M-ASD - F-ASD)] / 2   sex MAIN effect
%      bI = (M-ASD - M-Ctrl) - (F-ASD - F-Ctrl)
%      female simple group effect = bG - 0.5*bI ;  male = bG + 0.5*bI
%  (main effects are unweighted averages over the two levels of the other
%  factor, i.e. not weighted by the unequal cell sizes).  Age and MeanFD
%  are entered uncentred; centring would change only the intercept.
%  No site covariates (as in the "no_site" original).
Subj.Sex_c   = 0.5 * (Subj.Sex   == "M")   - 0.5 * (Subj.Sex   == "F");
Subj.Group_c = 0.5 * (Subj.Group == "ASD") - 0.5 * (Subj.Group == "CTRL");
Subj.Group01 = double(Subj.Group == "ASD");
Subj.Sex01   = double(Subj.Sex == "M");

FORMULA_FULL  = 'FC ~ Age + MeanFD + Sex_c*Group_c';
FORMULA_STRAT = 'FC ~ Age + MeanFD + Group';

VN_FULL  = {'Age', 'MeanFD', 'Sex_c', 'Group_c', 'FC'};
XFull    = [Subj.Age, Subj.MeanFD, Subj.Sex_c, Subj.Group_c];
VN_STRAT = {'Age', 'MeanFD', 'Group', 'FC'};       % Group = 0/1, ASD = 1
isM = Subj.Sex == "M";
isF = Subj.Sex == "F";
XMale    = [Subj.Age(isM), Subj.MeanFD(isM), Subj.Group01(isM)];
XFemale  = [Subj.Age(isF), Subj.MeanFD(isF), Subj.Group01(isF)];
fprintf('Full design: %d x %d, rank %d (with intercept)\n', N, size(XFull, 2) + 2, ...
        rank([ones(N, 1), XFull, XFull(:, 3) .* XFull(:, 4)]));
fprintf('Within-sex subgroups -- Male: %d, Female: %d\n', sum(isM), sum(isF));

mdlTmp = fitlm(XFull, randn(N, 1), FORMULA_FULL, 'VarNames', VN_FULL);   % dummy fit, only for names
coefNamesFull = mdlTmp.CoefficientNames;
clear mdlTmp
L_female = double(strcmp(coefNamesFull, 'Group_c')) - 0.5 * double(strcmp(coefNamesFull, 'Sex_c:Group_c'));
L_male   = double(strcmp(coefNamesFull, 'Group_c')) + 0.5 * double(strcmp(coefNamesFull, 'Sex_c:Group_c'));

%% ------------------------------------------------------------------------
%  5. Full effect-coded model + simple effects, and sex-stratified models
%  ------------------------------------------------------------------------
FC_test               = cell(dim1, dim2);
FC_test_sex           = cell(dim1, dim2);
FC_test_interact      = cell(dim1, dim2);
FC_test_simple_female = cell(dim1, dim2);
FC_test_simple_male   = cell(dim1, dim2);
FC_test_male          = cell(dim1, dim2);
FC_test_female        = cell(dim1, dim2);
mdlInfo = struct();
fprintf('Fitting full and stratified models for %d ROI pairs...\n', nnz(offDiag));
tic
for i = 1:dim1
    for j = 1:dim2
        if i == j
            [FC_test{i,j}, FC_test_sex{i,j}, FC_test_interact{i,j}, ...
             FC_test_simple_female{i,j}, FC_test_simple_male{i,j}, ...
             FC_test_male{i,j}, FC_test_female{i,j}] = deal(nan);
            continue
        end
        y = squeeze(FC_All(i, j, :));

        % --- full model, effect coded -------------------------------------
        mdl = fitlm(XFull, y, FORMULA_FULL, 'VarNames', VN_FULL);
        FC_test{i,j}               = coef_row(mdl, 'Group_c');        % group main effect
        FC_test_sex{i,j}           = coef_row(mdl, 'Sex_c');          % sex main effect
        FC_test_interact{i,j}      = coef_row(mdl, 'Sex_c:Group_c');  % interaction
        FC_test_simple_female{i,j} = contrast_row(mdl, L_female);     % ASD-Ctrl in females
        FC_test_simple_male{i,j}   = contrast_row(mdl, L_male);       % ASD-Ctrl in males

        % --- sex-stratified models (no sex term, no interaction) ----------
        % Same models as the old script's within-sex GLM (age, meanFD, group).
        mdlM = fitlm(XMale, y(isM), FORMULA_STRAT, 'VarNames', VN_STRAT);
        FC_test_male{i,j} = coef_row(mdlM, 'Group');
        mdlF = fitlm(XFemale, y(isF), FORMULA_STRAT, 'VarNames', VN_STRAT);
        FC_test_female{i,j} = coef_row(mdlF, 'Group');

        if mdl.NumObservations ~= N || mdlM.NumObservations ~= sum(isM) || mdlF.NumObservations ~= sum(isF)
            error('Missing FC values for ROI pair (%d,%d): fitlm dropped observations.', i, j);
        end
        if ~isfield(mdlInfo, 'full')
            mdlInfo.full = mdl; mdlInfo.male = mdlM; mdlInfo.female = mdlF;
        end
    end
end
fprintf('  done in %.1f s\n', toc);

%% ------------------------------------------------------------------------
%  6. Information for power analysis
%  ------------------------------------------------------------------------
fprintf('\n=== Model dimensions (for power analysis) ===\n');
fprintf('%-34s %4s %16s %5s\n', 'Model', 'N', 'Predictor terms', 'DFE');
pw = {'Full: FC ~ Age+MeanFD+Sex_c*Group_c', mdlInfo.full; ...
      'Male:   FC ~ Age+MeanFD+Group',       mdlInfo.male; ...
      'Female: FC ~ Age+MeanFD+Group',       mdlInfo.female};
for k = 1:size(pw, 1)
    m = pw{k, 2};
    fprintf('%-34s %4d %16d %5d\n', pw{k, 1}, m.NumObservations, m.NumCoefficients - 1, m.DFE);
end

%% ------------------------------------------------------------------------
%  7. ROI selection (unchanged from ABIDE_ThaCor_GLM_NTUH_loop_no_site.m)
%  ------------------------------------------------------------------------
% Somatosensory
ROI_soma_index = [];
ROI_soma_name  = [];
for i = 1:length(names)
    if ~isempty(cell2mat(strfind(names(i), 'PostCG')))        || ...
       ~isempty(cell2mat(strfind(names(i), 'Parietal Oper'))) || ...
       ~isempty(cell2mat(strfind(names(i), 'SPL')))           || ...
       ~isempty(cell2mat(strfind(names(i), 'aSMG')))          || ...
       ~isempty(cell2mat(strfind(names(i), 'pSMG')))
        ROI_soma_index = [ROI_soma_index, i];
        soma_name = char(names(i));
        ROI_soma_name = [ROI_soma_name, string(soma_name(15:end))];
    end
end

% Thalamus
ROI_tha_index = [];
ROI_tha_name  = [];
for i = 1:length(names)
    if ~isempty(cell2mat(strfind(names(i), 'Thalamus')))
        ROI_tha_index = [ROI_tha_index, i];
        thalamus_name = char(names(i));
        ROI_tha_name  = [ROI_tha_name, string(thalamus_name(15:end))];
    end
end
ROI_tha_name  = ["Thalamus R" "Thalamus L"];
ROI_soma_name = ["PostCG R" "PostCG L" "SPL R" "SPL L" "aSMG R" "aSMG L" "pSMG R" "pSMG L" "PO R" "PO L"];

% Auditory
ROI_au_index = [];
ROI_au_name  = [];
for i = 1:length(names)
    if ~isempty(cell2mat(strfind(names(i), 'HG')))   || ...
       ~isempty(cell2mat(strfind(names(i), 'pSTG'))) || ...
       ~isempty(cell2mat(strfind(names(i), 'aSTG')))
        Au_name     = char(names(i));
        Au_name_st  = cell2mat(strfind(names(i), '.'));
        Au_name_end = cell2mat(strfind(names(i), '('));
        Au_name_r   = cell2mat(strfind(names(i), 'r'));
        Au_name_l   = cell2mat(strfind(names(i), 'l'));
        if length(Au_name_st) == 1
            if Au_name_r(1) < Au_name_end
                ROI_au_index = [ROI_au_index, i];
                ROI_au_name  = [ROI_au_name, string([Au_name(Au_name_st+1:Au_name_r(1)-1) 'R'])];
            elseif Au_name_l(1) < Au_name_end
                ROI_au_index = [ROI_au_index, i];
                ROI_au_name  = [ROI_au_name, string([Au_name(Au_name_st+1:Au_name_l(3)-1) 'L'])];
            else
                ROI_au_index = [ROI_au_index, i];
                ROI_au_name  = [ROI_au_name, string(Au_name(Au_name_st+1:Au_name_end-1))];
            end
        end
    end
end
ROI_au_name = ["aSTG R", "aSTG L", "pSTG R", "pSTG L", "HG R", "HG L"];

% Visual
ROI_vi_index = [];
ROI_vi_name  = [];
for i = 1:length(names)
    if ~isempty(cell2mat(strfind(names(i), 'Visual')))
        Vi_name_st  = cell2mat(strfind(names(i), '.'));
        Vi_name_end = cell2mat(strfind(names(i), '('));
        if length(Vi_name_st) == 2
            Vi_name = char(names(i));
            ROI_vi_index = [ROI_vi_index, i];
            if length(Vi_name_end) == 2
                ROI_vi_name = [ROI_vi_name, string(Vi_name(Vi_name_st(1)+1:Vi_name_end(2)-1))];
            else
                ROI_vi_name = [ROI_vi_name, string(Vi_name(Vi_name_st(1)+1:Vi_name_end-1))];
            end
        end
    end
end

% Insular
ROI_ins_index = [];
ROI_ins_name  = [];
for i = 1:length(names)
    if ~isempty(cell2mat(strfind(names(i), 'Insular')))
        Ins_name_st  = cell2mat(strfind(names(i), '.'));
        Ins_name_end = cell2mat(strfind(names(i), '('));
        Ins_name = char(names(i));
        ROI_ins_index = [ROI_ins_index, i];
        ROI_ins_name  = [ROI_ins_name, string(Ins_name(Ins_name_st+1:Ins_name_end-1))];
    end
end
ROI_ins_name = ["IC R" "IC L"];

% The hard-coded display names must line up with the indices found
roiSets = {'tha', ROI_tha_index, ROI_tha_name; 'soma', ROI_soma_index, ROI_soma_name; ...
           'au', ROI_au_index, ROI_au_name; 'vi', ROI_vi_index, ROI_vi_name; ...
           'ins', ROI_ins_index, ROI_ins_name};
for k = 1:size(roiSets, 1)
    if isempty(roiSets{k, 2}) || numel(roiSets{k, 2}) ~= numel(roiSets{k, 3})
        error('ROI set "%s": %d indices but %d names.', roiSets{k, 1}, numel(roiSets{k, 2}), numel(roiSets{k, 3}));
    end
end

%% ------------------------------------------------------------------------
%  8. Submatrices + BH-FDR, per modality and per contrast
%  ------------------------------------------------------------------------
%  One FDR family per thalamus x modality submatrix per contrast (as before).
%  sub_extract's fdr_BH q values are cross-checked with bh_adjust and capped at 1.
modalities = { ...  % tag, row index, col index, row names, col names
    'ThaSoma', ROI_tha_index, ROI_soma_index, ROI_tha_name, ROI_soma_name; ...
    'ThaAu',   ROI_tha_index, ROI_au_index,   ROI_tha_name, ROI_au_name; ...
    'ThaVi',   ROI_tha_index, ROI_vi_index,   ROI_tha_name, ROI_vi_name; ...
    'ThaIns',  ROI_tha_index, ROI_ins_index,  ROI_tha_name, ROI_ins_name};
contrasts = { ...   % output prefix, title, result array
    'Test',               'group (main)',          FC_test; ...
    'Test_sex',           'sex (main)',            FC_test_sex; ...
    'Test_interact',      'group*sex',             FC_test_interact; ...
    'Test_simple_female', 'female group (simple)', FC_test_simple_female; ...
    'Test_simple_male',   'male group (simple)',   FC_test_simple_male; ...
    'Test_female',        'female group (strat.)', FC_test_female; ...
    'Test_male',          'male group (strat.)',   FC_test_male};

% All heatmaps (drawn by sub_extract; * = BH q <= 0.05) are saved as PNG in
% output_dir, one set per profile (file names carry the profile's match
% suffix).  Heatmaps that contain at least one FDR-significant ROI pair get
% the prefix "sig_".  This profile's old heatmaps (with and without "sig_")
% are removed first so that a stale significance label does not linger from
% a previous run.
Q_SIG      = 0.05;
SIG_TAG    = 'sig_';
FIG_PREFIX = sprintf('%s%s_heatmap_', OUTPUT_PREFIX, match_suffix);
if ~exist(output_dir, 'dir'), mkdir(output_dir); end
delete(fullfile(output_dir, [FIG_PREFIX '*.png']));
delete(fullfile(output_dir, [SIG_TAG FIG_PREFIX '*.png']));
savedFigs = {};
nSigFigs  = 0;

Results = struct();   % Results.<prefix>_<tag>, e.g. Results.Test_ThaSoma
for c = 1:size(contrasts, 1)
    for m = 1:size(modalities, 1)
        [tag, i1, i2, n1, n2] = modalities{m, :};
        varName = sprintf('%s_%s', contrasts{c, 1}, tag);
        tbl = call_sub_extract(sprintf('%s %s', tag, contrasts{c, 2}), i1, i2, n1, n2, contrasts{c, 3});
        hFig = gcf;   % heatmap figure just created by sub_extract
        Results.(varName) = cap_and_check_q(tbl, contrasts{c, 3}, i1, i2, varName);
        figName = [FIG_PREFIX varName '.png'];
        if any_significant(Results.(varName), Q_SIG)
            figName  = [SIG_TAG figName];
            nSigFigs = nSigFigs + 1;
        end
        figFile = fullfile(output_dir, figName);
        exportgraphics(hFig, figFile, 'Resolution', 300);
        savedFigs{end+1} = figFile; %#ok<AGROW>
    end
end
fprintf('\n  Heatmaps saved: %d (%d significant at BH q <= %.2f, prefixed "%s")\n', ...
    numel(savedFigs), nSigFigs, Q_SIG, SIG_TAG);
fprintf('    %s\n', savedFigs{:});
% Same variable names as before for downstream code (Test_ThaSoma, Test_sex_ThaAu, ...)
fn = fieldnames(Results);
for k = 1:numel(fn)
    eval(sprintf('%s = Results.%s;', fn{k}, fn{k}));
end

%% ------------------------------------------------------------------------
%  9. Excel export (same layout as the original loop script)
%  ------------------------------------------------------------------------
%  All    : full-model group / sex / interaction, then female / male simple
%           effects from the same model, per modality
%  Female : female-only stratified model
%  Male   : male-only stratified model
fprintf('\n  Exporting results to Excel...\n');
if ~exist(output_dir, 'dir'), mkdir(output_dir); end
outputFile = fullfile(output_dir, sprintf('%s%s.xlsx', OUTPUT_PREFIX, match_suffix));
if exist(outputFile, 'file'), delete(outputFile); end   % this script's own file only

allList = {};
for m = 1:size(modalities, 1)
    for p = {'Test', 'Test_sex', 'Test_interact', 'Test_simple_female', 'Test_simple_male'}
        v = sprintf('%s_%s', p{1}, modalities{m, 1});
        allList(end+1, :) = {v, Results.(v)}; %#ok<AGROW>
    end
end
femList = {}; maleList = {};
for m = 1:size(modalities, 1)
    v = sprintf('Test_female_%s', modalities{m, 1}); femList(end+1, :)  = {v, Results.(v)}; %#ok<AGROW>
    v = sprintf('Test_male_%s',   modalities{m, 1}); maleList(end+1, :) = {v, Results.(v)}; %#ok<AGROW>
end
sheet_defs = {'All', allList; 'Female', femList; 'Male', maleList};

for s = 1:size(sheet_defs, 1)
    sheet_name = sheet_defs{s, 1};
    tables     = sheet_defs{s, 2};
    combined   = {};
    cur_row    = 1;

    for t = 1:size(tables, 1)
        tbl_label = tables{t, 1};
        tbl       = tables{t, 2};
        [nr, nc]  = size(tbl);

        % Label row (separator between sub-tables)
        combined{cur_row, 1} = tbl_label;
        cur_row = cur_row + 1;

        % Write table contents
        for r = 1:nr
            for c = 1:nc
                v = tbl{r, c};
                if isnumeric(v) && isscalar(v) && ~isnan(v)
                    combined{cur_row + r - 1, c} = v;
                elseif isstring(v) || ischar(v)
                    combined{cur_row + r - 1, c} = char(v);
                else
                    combined{cur_row + r - 1, c} = '';
                end
            end
        end

        cur_row = cur_row + nr + 1;  % blank separator row between sub-tables
    end

    writecell(combined, outputFile, 'Sheet', sheet_name);
    fprintf('    Written sheet: %s\n', sheet_name);
end
fprintf('  Excel export complete: %s\n\n', outputFile);

end  % end profile loop

fprintf('All %d profile(s) processed.\n', numel(profile_hits));


%% ========================================================================
%  Local functions
%  ========================================================================
function row = coef_row(mdl, name)
% [beta, 95% CI half-width, p] of the coefficient called `name`.
    k = find(strcmp(mdl.CoefficientNames, name));
    if numel(k) ~= 1
        error('Coefficient "%s" not found in model (%s).', name, strjoin(mdl.CoefficientNames, ', '));
    end
    ci  = coefCI(mdl, 0.05);
    row = [mdl.Coefficients.Estimate(k), mdl.Coefficients.Estimate(k) - ci(k, 1), ...
           mdl.Coefficients.pValue(k)];
end

function row = contrast_row(mdl, L)
% [estimate, 95% CI half-width, p] of the linear combination L*beta.
% SE = sqrt(L*Cov*L'); p from coefTest (1-df F test == two-sided t test).
    L   = L(:)';
    est = L * mdl.Coefficients.Estimate;
    se  = sqrt(L * mdl.CoefficientCovariance * L');
    hw  = tinv(0.975, mdl.DFE) * se;
    p   = coefTest(mdl, L);
    row = [est, hw, p];
end

function tbl = call_sub_extract(label, idx1, idx2, name1, name2, test_matrix)
% Works with both sub_extract versions (NTUH: 5 inputs; ABIDE: title first).
    if nargin('sub_extract') == 6
        tbl = sub_extract(label, idx1, idx2, name1, name2, test_matrix);
    else
        tbl = sub_extract(idx1, idx2, name1, name2, test_matrix);
        title(label);
    end
end

function q = bh_adjust(p)
% Benjamini-Hochberg adjusted p values (q), capped at 1; NaNs are ignored.
    q = nan(size(p));
    ok = ~isnan(p);
    pv = p(ok);
    m  = numel(pv);
    [ps, ord] = sort(pv(:), 'ascend');
    qs = min(1, cummin(ps .* m ./ (1:m)', 'reverse'));
    qv = zeros(m, 1);
    qv(ord) = qs;
    q(ok) = qv;
end

function tbl = cap_and_check_q(tbl, M, idx1, idx2, label)
% Recompute BH q values for the submatrix with bh_adjust, check them against
% sub_extract's '_corrected_p' column, and store the capped (<= 1) value.
    n1 = numel(idx1); n2 = numel(idx2);
    p = nan(n1, n2);
    for a = 1:n1
        for b = 1:n2
            v = M{idx1(a), idx2(b)};
            if numel(v) == 3, p(a, b) = v(3); end
        end
    end
    q = reshape(bh_adjust(p(:)), n1, n2);
    for a = 1:n1
        for b = 1:n2
            if isnan(q(a, b)), continue; end
            qSub = tbl{a+1, 4*b+1};
            if abs(min(1, qSub) - q(a, b)) > 1e-12
                error('BH q mismatch in %s at (%d,%d): sub_extract %.6g vs bh_adjust %.6g', ...
                      label, a, b, qSub, q(a, b));
            end
            tbl{a+1, 4*b+1} = q(a, b);
        end
    end
end

function tf = any_significant(tbl, alpha)
% True if any BH q value ('_corrected_p' columns 5, 9, ...; data rows 2..end)
% of a sub_extract table is <= alpha.
    isSig = cellfun(@(v) isnumeric(v) && isscalar(v) && v <= alpha, tbl(2:end, 5:4:end));
    tf = any(isSig(:));
end

function out = strip_atlas(c)
% Drop the atlas prefix ("HO_atlas.", "Default_atlas.", ...) up to the first dot.
    out = regexprep(cellstr(c(:)'), '^[^.]*\.', '');
end

function n = common_prefix_len(a, b)
% Number of leading entries that are identical in cellstr a and b.
    m = min(numel(a), numel(b));
    d = find(~strcmp(a(1:m), b(1:m)), 1);
    if isempty(d), n = m; else, n = d - 1; end
end

function tf = histcounts_dup(x)
% Logical mask of entries whose value occurs more than once.
    [~, ~, ic] = unique(x);
    cnt = accumarray(ic, 1);
    tf = cnt(ic) > 1;
end

function out = ternary(cond, a, b)
    if cond, out = a; else, out = b; end
end
