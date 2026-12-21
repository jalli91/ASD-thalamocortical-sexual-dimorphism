%  S2_CYL_FC_difference_GLM_fitlm_effectcoded.m
%
%  NTUH cohort: thalamo-cortical FC group / sex / group x sex GLM with an
%  EFFECT-CODED design (Figure 2; Tables S3-S5), plus the sex-specific simple
%  group effects from the same full model.
%
%  Replaces legacy/S2_CYL_FC_difference_GLM_fitlm_dummycoded.m.
%  GLM coding and contrasts are the same as in
%  ../ABIDE/S4_ABIDE_ThaCor_GLM_NTUH_loop_no_site_effectcoded.m.
%
%  WHY EFFECT CODING
%  -----------------
%  The legacy script fitted, per ROI pair,
%        FC ~ age + meanFD + sex + group + sex*group
%  with 0/1 dummy codes (sex: male 1 / female 0; group: ASD 1 / NAC 0).  With
%  the product term in the model, the "group" coefficient is the ASD-vs-NAC
%  difference at sex = 0 (FEMALES only), and "sex" is the male-vs-female
%  difference in NAC only.  The interaction coefficient does not depend on
%  the coding.
%
%  Here (as reported in the published article, Section 2.5):
%      Sex_c   = +0.5 male,  -0.5 female
%      Group_c = +0.5 ASD,   -0.5 NAC
%      FC = b0 + bA*Age + bF*MeanFD + bS*Sex_c + bG*Group_c + bI*Sex_c*Group_c
%      bG = group main effect (unweighted average over sexes)
%      bS = sex main effect   (unweighted average over groups)
%      bI = (M-ASD - M-NAC) - (F-ASD - F-NAC)
%      female simple group effect = bG - 0.5*bI ;  male = bG + 0.5*bI
%  The full-model fit (and therefore bI, residuals, R^2) is identical to the
%  legacy model; only the meaning of the lower-order coefficients changes.
%
%  Sex-stratified models (Figure 3; Tables S6-S7) are in
%  S3_CYL_FC_difference_GLM_fitlm_sex.m.  They contain no interaction, so the
%  group coefficient is the same whether group is coded 0/1 or +/-0.5.
%
%  SAFEGUARDS added relative to the legacy script
%    * number of profile rows must equal number of CONN subject folders
%    * profile GROUP is checked against the folder prefix (conn_1 = NAC,
%      conn_2 = ASD) and profile Sex against gender_index.xlsx, so a row
%      misalignment between the profile sheet and the folder order stops the
%      script instead of silently mis-assigning covariates
%    * fitlm must never drop observations
%
%  OUTPUT (each cell = [beta, 95% CI half-width, p]; diagonal = NaN;
%  sub_extract adds the BH-FDR q value per modality)
%    FC_test                 group main effect (ASD - NAC)
%    FC_test_sex             sex main effect (male - female)
%    FC_test_interact        group x sex interaction
%    FC_test_simple_female   ASD - NAC within females (contrast, full model)
%    FC_test_simple_male     ASD - NAC within males   (contrast, full model)
%  Test_<contrast>_<modality> tables for ThaSoma / ThaAu / ThaVi / ThaIns.

clear all
close all

%% ------------------------------------------------------------------------
%  Settings (paths of the original analysis volume, kept for provenance)
%  ------------------------------------------------------------------------
dataDir     = '/Volumes/Milk/CYL/batch_output_0.01_0.08/';
profileFile = '/Volumes/Milk/CYL/Profile_sheet/All_profile.xlsx';
genderFile  = '/Volumes/Milk/CYL/Profile_sheet/gender_index.xlsx';
RESULT_REL  = fullfile('results', 'firstlevel', 'SBC_01', 'resultsROI_Subject001_Condition001.mat');

if isempty(which('fdr_BH'))
    error('fdr_BH.m is not on the MATLAB path; sub_extract needs it.');
end

%% ------------------------------------------------------------------------
%  1. Subject folders: conn_1* = NAC, conn_2* = ASD (same order as legacy)
%  ------------------------------------------------------------------------
file_list = dir(dataDir);
files_NAC = {};
files_ASD = {};
for i = 1:length(file_list)
    file_name = file_list(i).name;
    if startsWith(file_name, 'conn_1') && ~endsWith(file_name, '.mat')
        files_NAC{end+1} = file_name; %#ok<SAGROW>
    elseif startsWith(file_name, 'conn_2') && ~endsWith(file_name, '.mat')
        files_ASD{end+1} = file_name; %#ok<SAGROW>
    end
end
files_All = [files_NAC, files_ASD];          % FC_All is stacked in this order
SubNum    = numel(files_All);
folderGroup01 = [zeros(numel(files_NAC), 1); ones(numel(files_ASD), 1)];   % ASD = 1

%% ------------------------------------------------------------------------
%  2. Covariates from All_profile.xlsx (row i+1 <-> files_All{i}, as legacy)
%     col 2 = age (text, first 5 chars), col 3 = meanFD,
%     col 4 = sex (M1F0), col 5 = group (ASD1 NAC0)
%  ------------------------------------------------------------------------
Profile_All = readcell(profileFile);
if size(Profile_All, 1) - 1 ~= SubNum
    error('All_profile.xlsx has %d subject rows but %d CONN folders were found.', ...
          size(Profile_All, 1) - 1, SubNum);
end
Age = zeros(SubNum, 1); MeanFD = zeros(SubNum, 1);
Sex01 = zeros(SubNum, 1); Group01 = zeros(SubNum, 1);
for i = 1:SubNum
    Age(i)     = str2double(Profile_All{i+1, 2}(1:5));
    MeanFD(i)  = Profile_All{i+1, 3};
    Sex01(i)   = Profile_All{i+1, 4};
    Group01(i) = Profile_All{i+1, 5};
end
if any(isnan(Age)) || any(isnan(MeanFD))
    error('Missing age / meanFD in All_profile.xlsx.');
end
if ~all(ismember(Sex01, [0 1])) || ~all(ismember(Group01, [0 1]))
    error('Sex and group must be coded 0/1 in All_profile.xlsx.');
end

% --- alignment check 1: profile GROUP vs folder prefix ---------------------
bad = find(Group01 ~= folderGroup01);
if ~isempty(bad)
    error('Profile GROUP disagrees with folder prefix for row(s) %s (e.g. %s).', ...
          mat2str(bad'), files_All{bad(1)});
end

% --- alignment check 2: profile Sex vs gender_index.xlsx -------------------
gender_table = table2cell(readtable(genderFile));
for i = 1:SubNum
    code = files_All{i}(6:9);
    hit  = find(cellfun(@(x) ischar(x) && numel(x) >= 5 && strcmp(x(2:5), code), gender_table(:, 1)));
    if numel(hit) ~= 1
        error('Subject %s: found %d matching rows in gender_index.xlsx.', files_All{i}, numel(hit));
    end
    if gender_table{hit, 2} ~= Sex01(i)
        error('Subject %s: profile Sex (%d) disagrees with gender_index.xlsx (%d).', ...
              files_All{i}, Sex01(i), gender_table{hit, 2});
    end
end
fprintf('N = %d | M-ASD %d, M-NAC %d, F-ASD %d, F-NAC %d\n', SubNum, ...
        sum(Sex01 == 1 & Group01 == 1), sum(Sex01 == 1 & Group01 == 0), ...
        sum(Sex01 == 0 & Group01 == 1), sum(Sex01 == 0 & Group01 == 0));

%% ------------------------------------------------------------------------
%  3. Fisher-z FC matrices (ROI x ROI x subject)
%  ------------------------------------------------------------------------
FC_All = [];
for i = 1:SubNum
    L = load(fullfile(dataDir, files_All{i}, RESULT_REL), 'Z', 'names');
    if i == 1
        names = L.names;
    elseif ~isequal(L.names, names)
        error('ROI list of %s differs from the first subject.', files_All{i});
    end
    FC_All = cat(3, FC_All, L.Z);
end
[dim1, dim2, ~] = size(FC_All);

%% ------------------------------------------------------------------------
%  4. Effect-coded full model + simple effects
%  ------------------------------------------------------------------------
Sex_c   = Sex01   - 0.5;     % +0.5 male,  -0.5 female
Group_c = Group01 - 0.5;     % +0.5 ASD,   -0.5 NAC
FORMULA_FULL = 'FC ~ Age + MeanFD + Sex_c*Group_c';
VN_FULL      = {'Age', 'MeanFD', 'Sex_c', 'Group_c', 'FC'};
XFull        = [Age, MeanFD, Sex_c, Group_c];

mdlTmp = fitlm(XFull, randn(SubNum, 1), FORMULA_FULL, 'VarNames', VN_FULL);  % names only
coefNames = mdlTmp.CoefficientNames;
clear mdlTmp
L_female = double(strcmp(coefNames, 'Group_c')) - 0.5 * double(strcmp(coefNames, 'Sex_c:Group_c'));
L_male   = double(strcmp(coefNames, 'Group_c')) + 0.5 * double(strcmp(coefNames, 'Sex_c:Group_c'));

FC_test               = cell(dim1, dim2);
FC_test_sex           = cell(dim1, dim2);
FC_test_interact      = cell(dim1, dim2);
FC_test_simple_female = cell(dim1, dim2);
FC_test_simple_male   = cell(dim1, dim2);
fprintf('Fitting %d ROI pairs...\n', dim1 * dim2 - min(dim1, dim2));
tic
for i = 1:dim1
    for j = 1:dim2
        if i == j
            [FC_test{i,j}, FC_test_sex{i,j}, FC_test_interact{i,j}, ...
             FC_test_simple_female{i,j}, FC_test_simple_male{i,j}] = deal(nan);
            continue
        end
        y   = squeeze(FC_All(i, j, :));
        mdl = fitlm(XFull, y, FORMULA_FULL, 'VarNames', VN_FULL);
        if mdl.NumObservations ~= SubNum
            error('fitlm dropped observations for ROI pair (%d,%d).', i, j);
        end
        FC_test{i,j}               = coef_row(mdl, 'Group_c');
        FC_test_sex{i,j}           = coef_row(mdl, 'Sex_c');
        FC_test_interact{i,j}      = coef_row(mdl, 'Sex_c:Group_c');
        FC_test_simple_female{i,j} = contrast_row(mdl, L_female);
        FC_test_simple_male{i,j}   = contrast_row(mdl, L_male);
    end
end
fprintf('  done in %.1f s\n', toc);

%% ------------------------------------------------------------------------
%  5. ROI selection (unchanged from the legacy script)
%  ------------------------------------------------------------------------
% Somatosensory
ROI_soma_index = [];
for i = 1:length(names)
    if ~isempty(cell2mat(strfind(names(i), 'PostCG')))        || ...
       ~isempty(cell2mat(strfind(names(i), 'Parietal Oper'))) || ...
       ~isempty(cell2mat(strfind(names(i), 'SPL')))           || ...
       ~isempty(cell2mat(strfind(names(i), 'aSMG')))          || ...
       ~isempty(cell2mat(strfind(names(i), 'pSMG')))
        ROI_soma_index = [ROI_soma_index, i]; %#ok<AGROW>
    end
end
ROI_soma_name = ["PostCG R" "PostCG L" "SPL R" "SPL L" "aSMG R" "aSMG L" "pSMG R" "pSMG L" "PO R" "PO L"];

% Thalamus
ROI_tha_index = [];
for i = 1:length(names)
    if ~isempty(cell2mat(strfind(names(i), 'Thalamus')))
        ROI_tha_index = [ROI_tha_index, i]; %#ok<AGROW>
    end
end
ROI_tha_name = ["Thalamus R" "Thalamus L"];

% Auditory (ref: Linke et al., 2018)
ROI_au_index = [];
for i = 1:length(names)
    if ~isempty(cell2mat(strfind(names(i), 'HG')))   || ...
       ~isempty(cell2mat(strfind(names(i), 'pSTG'))) || ...
       ~isempty(cell2mat(strfind(names(i), 'aSTG')))
        if length(cell2mat(strfind(names(i), '.'))) == 1
            ROI_au_index = [ROI_au_index, i]; %#ok<AGROW>
        end
    end
end
ROI_au_name = ["aSTG R", "aSTG L", "pSTG R", "pSTG L", "HG R", "HG L"];

% Visual (CONN network atlas)
ROI_vi_index = [];
ROI_vi_name  = [];
for i = 1:length(names)
    if ~isempty(cell2mat(strfind(names(i), 'Visual')))
        Vi_name_st  = cell2mat(strfind(names(i), '.'));
        Vi_name_end = cell2mat(strfind(names(i), '('));
        if length(Vi_name_st) == 2
            Vi_name = char(names(i));
            ROI_vi_index = [ROI_vi_index, i]; %#ok<AGROW>
            if length(Vi_name_end) == 2
                ROI_vi_name = [ROI_vi_name, string(Vi_name(Vi_name_st(1)+1:Vi_name_end(2)-1))]; %#ok<AGROW>
            else
                ROI_vi_name = [ROI_vi_name, string(Vi_name(Vi_name_st(1)+1:Vi_name_end-1))]; %#ok<AGROW>
            end
        end
    end
end

% Insula (gustatory)
ROI_ins_index = [];
for i = 1:length(names)
    if ~isempty(cell2mat(strfind(names(i), 'Insular')))
        ROI_ins_index = [ROI_ins_index, i]; %#ok<AGROW>
    end
end
ROI_ins_name = ["IC R" "IC L"];

% Hard-coded display names must line up with the indices found
roiSets = {'tha', ROI_tha_index, ROI_tha_name; 'soma', ROI_soma_index, ROI_soma_name; ...
           'au', ROI_au_index, ROI_au_name; 'vi', ROI_vi_index, ROI_vi_name; ...
           'ins', ROI_ins_index, ROI_ins_name};
for k = 1:size(roiSets, 1)
    if isempty(roiSets{k, 2}) || numel(roiSets{k, 2}) ~= numel(roiSets{k, 3})
        error('ROI set "%s": %d indices but %d names.', roiSets{k, 1}, numel(roiSets{k, 2}), numel(roiSets{k, 3}));
    end
end

%% ------------------------------------------------------------------------
%  6. Submatrices + BH-FDR within each modality (sub_extract, 5-input version)
%  ------------------------------------------------------------------------
modalities = { ...
    'ThaSoma', ROI_tha_index, ROI_soma_index, ROI_tha_name, ROI_soma_name; ...
    'ThaAu',   ROI_tha_index, ROI_au_index,   ROI_tha_name, ROI_au_name; ...
    'ThaVi',   ROI_tha_index, ROI_vi_index,   ROI_tha_name, ROI_vi_name; ...
    'ThaIns',  ROI_tha_index, ROI_ins_index,  ROI_tha_name, ROI_ins_name};
contrasts = { ...
    'Test',               'group (main)',          FC_test; ...
    'Test_sex',           'sex (main)',            FC_test_sex; ...
    'Test_interact',      'group*sex',             FC_test_interact; ...
    'Test_simple_female', 'female group (simple)', FC_test_simple_female; ...
    'Test_simple_male',   'male group (simple)',   FC_test_simple_male};

for c = 1:size(contrasts, 1)
    for m = 1:size(modalities, 1)
        [tag, i1, i2, n1, n2] = modalities{m, :};
        varName = sprintf('%s_%s', contrasts{c, 1}, tag);   % e.g. Test_ThaAu
        tbl = sub_extract(i1, i2, n1, n2, contrasts{c, 3});
        title(sprintf('%s %s', tag, contrasts{c, 2}));
        eval(sprintf('%s = tbl;', varName));
    end
end

%% ========================================================================
%  Local functions
%  ========================================================================
function row = coef_row(mdl, name)
% [beta, 95% CI half-width, p] of the coefficient called `name`.
    k = find(strcmp(mdl.CoefficientNames, name));
    if numel(k) ~= 1
        error('Coefficient "%s" not found in model.', name);
    end
    ci  = coefCI(mdl, 0.05);
    row = [mdl.Coefficients.Estimate(k), mdl.Coefficients.Estimate(k) - ci(k, 1), ...
           mdl.Coefficients.pValue(k)];
end

function row = contrast_row(mdl, L)
% [estimate, 95% CI half-width, p] of the linear combination L*beta.
    L   = L(:)';
    est = L * mdl.Coefficients.Estimate;
    se  = sqrt(L * mdl.CoefficientCovariance * L');
    hw  = tinv(0.975, mdl.DFE) * se;
    p   = coefTest(mdl, L);
    row = [est, hw, p];
end
