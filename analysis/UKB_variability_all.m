%% =========================================================================
%  UKB_variability_all.m
%  All MATLAB analyses for "Brain connectivity variability in ageing and
%  degenerative diseases", in ONE file, split into self-contained sections.
%
%  DESIGN RULE (from S3 onwards)
%  -----------------------------
%  Nothing after S3 recomputes variability. Every section loads the
%  pre-computed .mat files under CFG.proj, whose variable names are documented
%  below, and every association is fitted with LMM_with_EffectSizes_Full, which
%  returns one tidy table (xname, yname, t, p, DF, std_beta, ci1, ci2,
%  is_binary, Partial_R2).
%
%  PRECOMPUTED FILES (CFG.proj)
%  ---------------------------
%   ukb_glasser_variability_2_0.mat     var_glasser_2_0       40223 x 360
%                                       fMRI_Glasser_eID_2_0  40223 x 1
%   ukb_glasser_variability_3_0.mat     var_glasser_3_0       2998 x 360
%                                       fMRI_Glasser_eID_3_0  2998 x 1
%   ukb_glasser_variability_2_0_noGS.mat var_glasser_noGlobal 40211 x 360
%                                       fMRI_Glasser_eID_2_0  40211 x 1
%   ukb_Scheafer7n100p_variability_2_0.mat  var_Scheafer7n100p_2_0  40348 x 100
%                                           fMRI_Scheafer7n100p_eID_2_0
%   ukb_Scheafer7n200p_variability_2_0.mat  var_Scheafer7n200p_2_0  40311 x 200
%   ukb_Scheafer7n400p_variability_2_0.mat  var_Scheafer7n400p_2_0  40185 x 400
%   ukb_glasser+s1_variability_2_0.mat  var_glasser_s1_2_0   40206 x 16
%   ukb_behaviour_variables.mat
%       UKB_BrainXY          36861 x 420   eid + covariates + roi_001..roi_360
%       Y360p_roi            36861 x 364   eid, HeadMotion_2_0, SNR_2_0, roi_*, MeanVar
%       Y360p_PosNeg         36861 x 3     eid, Pos, Neg          <- published
%       MaskPos / MaskNeg    1 x 361       published Vpos / Vneg mask (191 / 77)
%       VroiTAge/PAge/...    1 x 361       published age LMM results
%       Y360p_roi_3_0        2758 x 364    instance 3
%       Y360p_PosNeg_ac      2519 x 3      annual change
%       UKB_BrainImagingVars 43605 x 1113  structural / diffusion IDPs
%   ukb_variability_workspace_20241205.mat
%       ADNI3Pos / ADNI3Neg  903 x 1       ADNI Vpos / Vneg scores
%       ADNI3_fMRI_data_qc_group 903 x 23  PTID, Group, Sex, Age, mean_fd,
%                                          CN2AD/CN2MCI/MCI2AD, ...
%
%  HOW TO USE
%  ----------
%  * Every section starts with `if ~ismember('Sx', SKIP)` and ends with `end`,
%    so you can run the whole file, skip the heavy ones, or put the cursor in
%    one section and press Run Section (Ctrl+Enter).
%  * Section 0 must be run first in a fresh session.
%
%  SECTION MAP
%    S0  config                                           -- always run
%    S1  variability from raw time series (only if you really need to recompute)
%    S2  sensitivity: Schaefer / no-GS (reads precomputed mats)
%    S3  phenotypes + age model + Vpos/Vneg (reads precomputed workspace)
%    S4  brain structure / microstructure LMM  -> SM T5
%    S5  GWAS: phenotype file + PLINK2 + merge
%    S6  GWAS post-process (FUMA / LDSC inputs)
%    S7  APOE4 / AD-PRS / dementia
%    S8  ADNI3 group comparison
%    S9  PWAS: plasma proteins vs Vpos/Vneg        -> SM T8
%    S9  PWAS: plasma proteins vs Vpos/Vneg  -> SM T8
% =========================================================================

%% ======================= SECTION 0 · CONFIG ==============================
if ~exist('CFG', 'var')

CFG.root = '/public/home/zhangjie/ZJLab/UKBiobank_Project';
CFG.proj = fullfile(CFG.root, 'project', 'Variability_Aging');
CFG.data = fullfile(CFG.root, 'data');
CFG.res  = fullfile(CFG.proj, 'results_pipeline');       % all outputs
CFG.log  = fullfile(CFG.res, 'logs');

% ---- precomputed variability / workspace files -------------------------
CFG.var_2_0   = fullfile(CFG.proj, 'ukb_glasser_variability_2_0.mat');
CFG.var_3_0   = fullfile(CFG.proj, 'ukb_glasser_variability_3_0.mat');
CFG.var_noGS  = fullfile(CFG.proj, 'ukb_glasser_variability_2_0_noGS.mat');
CFG.var_s1    = fullfile(CFG.proj, 'ukb_glasser+s1_variability_2_0.mat');
CFG.workspace_behav = fullfile(CFG.proj, 'ukb_behaviour_variables.mat');
CFG.workspace_adni  = fullfile(CFG.proj, 'ukb_variability_workspace_20241205.mat');

% ---- raw inputs (only S1/S2/S5/S7 need these) --------------------------
CFG.ts_2_0     = fullfile(CFG.data, 'imaging', 'fMRI', 'ukb_glasser_ts_2_0.mat');
CFG.ts_3_0     = fullfile(CFG.data, 'imaging', 'fMRI', 'ukb_glasser_ts_3_0.mat');
CFG.brain_cov  = fullfile(CFG.data, 'table', 'UKB_BrainMRICov.txt');
CFG.brain_idps = fullfile(CFG.data, 'table', 'UKB_BrainImagingVars.csv');
CFG.prs        = fullfile(CFG.data, 'table', 'UKB_PRS.csv');
CFG.gene       = fullfile(CFG.data, 'gene');
CFG.gene_cov   = fullfile(CFG.gene, 'UKB_GeneCov_MRI.txt');
CFG.gene_keep  = fullfile(CFG.gene, 'UKB_GeneMRI_keep.txt');
CFG.apoe4      = fullfile(CFG.gene, 'APOE4_genetype.txt');
CFG.ad_genes   = fullfile(CFG.gene, 'AD_genetype.txt');
CFG.dementia   = fullfile(CFG.root, 'project', 'Structure_Function_Coupling_Aging', 'UKB_Dementia.csv');

% ---- external tools ----------------------------------------------------
CFG.plink2   = '/home1/zhangjie/DataAnalysis/wxr_toolbox/toobox_other/plink2_linux_x86_64_20191030/plink2';

% Genotype input: the project's own QC'd per-chromosome files (35,638 imaging
% participants, 8,608,580 variants) - the same set behind the merged
% data/gene/ukb_imp_QCed_MRI_v4 used by the 2025-01 run.
% Alternative that matches the SFC paper exactly:
%   CFG.bfile_prefix = '/public/home/ISTBI_data/UKB/gene/v3/QCed';
%   CFG.bfile_suffix = '_v3';
CFG.bfile_prefix = fullfile(CFG.gene, 'ukb_imp_chr');
CFG.bfile_suffix = '_MRI_v4_qc_final';

% ---- parameters --------------------------------------------------------
CFG.fd_max    = 0.2;
CFG.windows   = 20:10:50;
CFG.n_parcel  = 360;
CFG.alpha_roi = 0.05 / 360;
CFG.seed      = 123;

% age-effect model:  y_roi ~ Age + covars + (1|centre)
CFG.age_x     = 'AgeAttend_2_0';
CFG.age_covar = {'Sex_0_0','Race_1','Race_2','Race_3','Race_4', ...
                 'HeadMotion_2_0','SNR_2_0','Vol_WB_TIV_2_0'};

% GWAS design (SFC template, no TDI  -> keeps N ~ 25k)
CFG.gwas_covar = ['Sex_0_0,AgeAttend_2_0,AgeAttend_2_0_c2,BMI_2_0,' ...
                  'HeadMotion_2_0,SNR_2_0,Vol_WB_TIV_2_0,Centre_2_0,PC1-PC20'];
CFG.gwas_maf  = 0.01;
CFG.gwas_geno = 0.05;
CFG.gwas_hwe  = 1e-6;
CFG.gwas_chr  = 1:22;
% Parallelism: n_workers PLINK2 processes x plink_threads threads each must
% fit the allocation. 8 x 4 = 32 threads on a 12-CPU node thrashes (observed:
% 45 min for 5 of 66 MB on chr1). Keep n_workers*threads <= allocated CPUs.
CFG.n_workers     = 3;
CFG.plink_threads = 4;   % 3 x 4 = 12 threads, matches a -n 12 allocation

% Polygenic-score screen. 'targeted' fits only the pre-specified scores
% (APOE4 + AD PRS) for the manuscript; 'all' additionally screens every PRS in
% UKB_PRS.csv and writes PRS_VposNeg.csv for the supplement. The full screen
% gave 3/174 Bonferroni hits (BMI, height) with partial R2 <= 0.1%, so it is
% not used in the main text.
CFG.prs_mode    = 'targeted';      % 'targeted' | 'all'
CFG.prs_targets = {'alzheimer_s_disease_AD'};

% use the published Vpos/Vneg (Y360p_PosNeg) rather than re-deriving them
% from a new mask; set to false to propagate the re-estimated mask instead.
CFG.use_published_posneg = true;

% ---- which sections to run --------------------------------------------
if ~exist('SKIP', 'var')
    env_skip = getenv('UKB_SKIP');
    if isempty(env_skip); SKIP = {}; else; SKIP = strsplit(env_skip, ','); end
end

% ---- MATLAB path -------------------------------------------------------
addpath('/home1/zhangjie/DataAnalysis/wxr_toolbox/toolbox_matlab/WU_LabsTools'); % func_arch_var
addpath('/home1/zhangjie/ZJLab/ZJLab_Toolset');                                  % LMM_with_EffectSizes_Full
addpath(fullfile(CFG.root, 'project', 'Detecting_Compensation_Effects_of_Aging_Using_PID', 'code', 'function'));
addpath(CFG.proj);

if ~exist(CFG.res, 'dir'); mkdir(CFG.res); end
if ~exist(CFG.log, 'dir'); mkdir(CFG.log); end
fprintf('CFG ready. results -> %s\n', CFG.res);
end


%% =============== SECTION 1 · RECOMPUTE VARIABILITY (optional) ==========
% Only run this if you want to rebuild the variability matrix from the raw
% time series. S3 and everything after it read the .mat file written here
% (or the pre-existing one in CFG.proj), never the raw series.
if ~ismember('S1', SKIP)

outdir = CFG.proj;                       % keep the legacy file names/locations
S = load(CFG.ts_2_0);
TS = S.fMRI_Glasser_TS_2_0;  eID = S.fMRI_Glasser_eID_2_0;

bad = false(numel(TS), 1);
for i = 1:numel(TS)
    bad(i) = isempty(TS{i}) || any(isnan(TS{i}(:)));
end
fprintf('Glasser 2.0: %d series, %d dropped\n', numel(TS), sum(bad));
TS(bad) = []; eID(bad) = [];

if exist(CFG.var_2_0, 'file') && ~exist([CFG.var_2_0 '.bak'], 'file')
    copyfile(CFG.var_2_0, [CFG.var_2_0 '.bak']);      % keep the original once
    fprintf('S1: backed up the existing matrix to %s.bak\n', CFG.var_2_0);
end
if isempty(gcp('nocreate')); parpool(20); end
var_glasser_2_0 = zeros(numel(eID), CFG.n_parcel);
parfor i = 1:numel(eID)
    var_glasser_2_0(i, :) = func_arch_var(TS{i}', CFG.windows);
end
fMRI_Glasser_eID_2_0 = eID; %#ok<NASGU>
save(CFG.var_2_0, 'var_glasser_2_0', 'fMRI_Glasser_eID_2_0', '-v7');
fprintf('S1 done: %d subjects -> %s\n', numel(eID), CFG.var_2_0);

if exist(CFG.ts_3_0, 'file')
    S3 = load(CFG.ts_3_0);
    TS3 = S3.fMRI_Glasser_TS_3_0;  eID3 = S3.fMRI_Glasser_eID_3_0;
    bad3 = false(numel(TS3), 1);
    for i = 1:numel(TS3)
        bad3(i) = isempty(TS3{i}) || any(isnan(TS3{i}(:)));
    end
    TS3(bad3) = []; eID3(bad3) = [];
    var_glasser_3_0 = zeros(numel(eID3), CFG.n_parcel);
    parfor i = 1:numel(eID3)
        var_glasser_3_0(i, :) = func_arch_var(TS3{i}', CFG.windows);
    end
    fMRI_Glasser_eID_3_0 = eID3; %#ok<NASGU>
    save(CFG.var_3_0, 'var_glasser_3_0', 'fMRI_Glasser_eID_3_0', '-v7');
    fprintf('S1 done: instance 3 -> %d subjects\n', numel(eID3));
end
end


%% ====== SECTION 2 · SENSITIVITY (parcellation / window / GSR) =========
% Three comparisons, each with four panels:
%   a mean spatial pattern (both maps projected to fsaverage5)
%   b subject-level spatial correlation distribution
%   c Vpos/Vneg agreement across participants
%   d age t-map rendered on the cortex (separate figure)
% All computation and plotting lives in UKB_variability_sensitivity.m.
%
% OUTPUT (CFG.res/sensitivity/)
%   sens_summary.csv, sens_subject_r.csv
%   sens_<comparison>_metrics.pdf/.png, sens_<comparison>_brain.pdf/.png
if ~ismember('S2', SKIP)
    here = fileparts(mfilename('fullpath'));
    run(fullfile(here, 'UKB_variability_sensitivity.m'));
end


%% ====== SECTION 3 · PHENOTYPES, AGE MODEL, Vpos/Vneg (precomputed) ======
% Reads ukb_behaviour_variables.mat: no variability is recomputed and no
% subjects are dropped here - UKB_BrainXY already contains the 36,861
% participants that survived FD <= 0.2 mm.
%
% Age model:  roi ~ Age + Sex + Race + HeadMotion + SNR + TIV + (1|Centre)
% Reported with LMM_with_EffectSizes_Full, which standardises y and
% continuous x, so std_beta = SD of variability per SD of age. The raw-scale
% beta is recovered as std_beta * sd(roi) and written alongside.
%
% OUTPUTS (CFG.res/phenotypes/)
%   UKB_phenotypes.mat                 T, PN, age_tab, mask_new, mask_pub
%   Y360p_PosNeg.txt                   eid Pos Neg       (published scores)
%   UKB_VPosNeg_z.csv                  userId Pos Neg    (z-scored, PHESANT)
%   GWAS_pheno_PosNeg.txt              FID IID Pos Neg   (PLINK2)
%   age_effect_360.csv                 SM T3 source table
%   SM_T3_age_effect_networks.csv
%   mask_comparison.csv
if ~ismember('S3', SKIP)

outdir = fullfile(CFG.res, 'phenotypes');
if ~exist(outdir, 'dir'); mkdir(outdir); end
assert(exist(CFG.workspace_behav, 'file') == 2, ...
       'precomputed workspace not found: %s', CFG.workspace_behav);

% ---- 3.1 load the precomputed analysis table ---------------------------
need = {'UKB_BrainXY','UKB_BrainMRICov','Y360p_PosNeg','MaskPos','MaskNeg', ...
        'VroiTAge','VroiPAge','VroiBetaAge','VroiDFAge'};
S = load(CFG.workspace_behav, need{:});

T  = S.UKB_BrainXY;
PN = S.Y360p_PosNeg;
assert(height(T) == 36861, 'UKB_BrainXY has %d rows, expected 36,861', height(T));
fprintf('S3: UKB_BrainXY %d x %d (precomputed, FD <= %.2f mm)\n', ...
    height(T), width(T), CFG.fd_max);

% add any covariate missing from UKB_BrainXY (e.g. SNR_2_0)
want = [CFG.age_covar, {'Centre_0_0', CFG.age_x}];
have = T.Properties.VariableNames;
miss = setdiff(want, have);
if ~isempty(miss)
    C = S.UKB_BrainMRICov(:, [{'eid'}, intersect(miss, S.UKB_BrainMRICov.Properties.VariableNames)]);
    T = innerjoin(T, C);
    fprintf('S3: pulled %d covariate(s) from UKB_BrainMRICov: %s\n', ...
        width(C) - 1, strjoin(miss, ', '));
end
still = setdiff(want, T.Properties.VariableNames);
assert(isempty(still), 'missing covariates after merge: %s', strjoin(still, ', '));

YList = arrayfun(@(k) sprintf('roi_%03d', k), 1:CFG.n_parcel, 'UniformOutput', false)';
YList = YList(ismember(YList, T.Properties.VariableNames));

% ---- 3.2 age-effect LMM (one tidy table) ------------------------------
covFormula = strjoin([CFG.age_covar, {'(1|Centre_0_0)'}], '+');
t0 = tic;
res = LMM_with_EffectSizes_Full(T, covFormula, {CFG.age_x}, YList);
fprintf('S3: age LMM finished in %.1f min (%d models)\n', toc(t0)/60, height(res));

sdY = std(T{:, res.yname}, 0, 1, 'omitnan')';
age_tab = table(res.yname, res.std_beta .* sdY, ((res.ci2 - res.ci1)/3.92) .* sdY, ...
                res.DF, res.t, res.p, ...
                'VariableNames', {'region','beta','se','df','t','p'});
age_tab.std_beta = res.std_beta;
age_tab.p_bonf   = min(age_tab.p * CFG.n_parcel, 1);
age_tab.mask     = zeros(height(age_tab), 1);
sig = age_tab.p < CFG.alpha_roi;
age_tab.mask(sig & age_tab.t > 0) =  1;
age_tab.mask(sig & age_tab.t < 0) = -1;
writetable(age_tab, fullfile(outdir, 'age_effect_360.csv'));
fprintf('S3: new mask -> %d Vpos / %d Vneg regions\n', ...
    sum(age_tab.mask == 1), sum(age_tab.mask == -1));

% ---- 3.2b cross-check against the published age t-map -----------------
if isfield(S, 'VroiTAge') && numel(S.VroiTAge) >= CFG.n_parcel
    r_pub = corr(age_tab.t, S.VroiTAge(1:CFG.n_parcel)', 'rows', 'pairwise');
    fprintf('S3: r(new t-map, published VroiTAge) = %.3f\n', r_pub);
end

% ---- 3.3 compare with the published mask ------------------------------
pub_pos = find(S.MaskPos(1:min(360, numel(S.MaskPos))));
pub_neg = find(S.MaskNeg(1:min(360, numel(S.MaskNeg))));
new_pos = find(age_tab.mask ==  1);
new_neg = find(age_tab.mask == -1);
cmp = table(["published"; "re-estimated"], [numel(pub_pos); numel(new_pos)], ...
            [numel(pub_neg); numel(new_neg)], ...
            [numel(intersect(pub_pos, new_pos)); numel(intersect(pub_pos, new_pos))], ...
            [numel(intersect(pub_neg, new_neg)); numel(intersect(pub_neg, new_neg))], ...
            'VariableNames', {'mask','n_Vpos','n_Vneg','overlap_Vpos','overlap_Vneg'});
writetable(cmp, fullfile(outdir, 'mask_comparison.csv'));
fprintf('S3: overlap with published mask - Vpos %d/%d, Vneg %d/%d\n', ...
    cmp.overlap_Vpos(2), numel(pub_pos), cmp.overlap_Vneg(2), numel(pub_neg));

% ---- 3.3b sample funnel (written to Fig 1) ----------------------------
rel   = load(CFG.var_2_0, 'fMRI_Glasser_eID_2_0');
n_rel = numel(rel.fMRI_Glasser_eID_2_0);
need_all = [CFG.age_x, CFG.age_covar, {'Centre_0_0'}];
n_complete = sum(all(~isnan(T{:, need_all}), 2));
n_modelled = sum(all(~isnan(T{:, need_all}), 2) & ~all(isnan(T{:, YList}), 2));
funnel = table(["release"; "after_FD_0.2mm"; "complete_covariates"; "entered_LMM"], ...
               [n_rel; height(T); n_complete; n_modelled], ...
               'VariableNames', {'step','n'});
writetable(funnel, fullfile(outdir, 'qc_funnel.csv'));
disp(funnel);
fprintf('S3: age model n = %d (df = %d)\n', n_modelled, round(median(age_tab.df)));

% ---- 3.4 Vpos / Vneg scores ------------------------------------------
mask_new = age_tab.mask;
if CFG.use_published_posneg
    Pos = PN.Pos;  Neg = PN.Neg;  mask_used = 'published (Y360p_PosNeg)';
else
    Pos = mean(T{:, YList(mask_new ==  1)}, 2);
    Neg = mean(T{:, YList(mask_new == -1)}, 2);
    PN = table(T.eid, Pos, Neg, 'VariableNames', {'eid','Pos','Neg'});
    mask_used = 're-estimated';
end
fprintf('S3: Vpos/Vneg from %s; r = %.3f\n', mask_used, corr(Pos, Neg));

writetable(PN, fullfile(outdir, 'Y360p_PosNeg.txt'), 'Delimiter', ' ');
Z = table(PN.eid, zscore(Pos), zscore(Neg), 'VariableNames', {'userId','Pos','Neg'});
writetable(Z, fullfile(outdir, 'UKB_VPosNeg_z.csv'));
G = table(PN.eid, PN.eid, Pos, Neg, 'VariableNames', {'FID','IID','Pos','Neg'});
writetable(G, fullfile(outdir, 'GWAS_pheno_PosNeg.txt'), 'Delimiter', ' ', 'FileType', 'text');

% ---- 3.5 network / PCA table for SM T3 --------------------------------
netdir = '/public/home/zhangjie/DataAnalysis/wxr_UKB';
sets = {'UKB_VarPCA.csv',     {'PC1','PC2','PC3','PC4','PC5'}; ...
        'UKB_VarPC1Band.csv', {'Band1','Band2','Band3'}; ...
        'UKB_VarYeo7Net.csv', {'Visual','Somatomotor','DorsalAttention', ...
                               'VentralAttention','Limbic','Frontoparietal','Default'}};
rows = {};
for f = 1:size(sets, 1)
    fn = fullfile(netdir, sets{f, 1});
    if ~exist(fn, 'file'); warning('missing %s', fn); continue; end
    N = readtable(fn);  N.Properties.VariableNames{1} = 'eid';
    N = innerjoin(T(:, [{'eid'}, CFG.age_covar, {'Centre_0_0'}]), N);
    r = LMM_with_EffectSizes_Full(N, covFormula, {CFG.age_x}, sets{f, 2});
    rows = [rows; table(r.yname, r.std_beta, r.t, r.p, r.DF, ...
        'VariableNames', {'outcome','std_beta','t','p','df'})]; %#ok<AGROW>
end
SM3 = vertcat(rows{:});
SM3.p_bonf = min(SM3.p * height(SM3), 1);
writetable(SM3, fullfile(outdir, 'SM_T3_age_effect_networks.csv'));

% ---- 3.6 save everything downstream needs -----------------------------
save(fullfile(outdir, 'UKB_phenotypes.mat'), 'T', 'PN', 'age_tab', 'mask_new', ...
     'pub_pos', 'pub_neg', 'YList', 'CFG', '-v7.3');
fprintf('S3 done -> %s\n', outdir);
end


%% ================ SECTION 4 · BRAIN STRUCTURE / MICROSTRUCTURE ==========
% IDP ~ Vpos + Vneg + sex + age + race + head motion + SNR + TIV + (1|centre)
% Both exposures in the same model, so each is adjusted for the other.
% OUTPUT: CFG.res/structure/SM_T5_BrainWES.csv
if ~ismember('S4', SKIP)

outdir = fullfile(CFG.res, 'structure');
if ~exist(outdir, 'dir'); mkdir(outdir); end
P = load(fullfile(CFG.res, 'phenotypes', 'UKB_phenotypes.mat'), 'T', 'PN');
T = P.T;  PN = P.PN;
T = innerjoin(T(:, [{'eid'}, CFG.age_covar, {'Centre_0_0'}]), PN);

% IDPs come from the same precomputed workspace
S = load(CFG.workspace_behav, 'UKB_BrainImagingVars');
IDP = S.UKB_BrainImagingVars;
T = innerjoin(T, IDP);

YList = setdiff(IDP.Properties.VariableNames, {'eid'}, 'stable');
% keep instance-2 measurements only: Vpos/Vneg come from the instance-2 scan,
% so instance-3 IDPs (acquired years later) are not contemporaneous
n_before = numel(YList);
YList = YList(endsWith(YList, '_2_0'));
fprintf('S4: N = %d, %d IDPs (dropped %d instance-3 measures)\n', ...
    height(T), numel(YList), n_before - numel(YList));

covFormula = strjoin([CFG.age_covar, {'(1|Centre_0_0)'}], '+');
res = LMM_with_EffectSizes_Full(T, covFormula, {'Pos','Neg'}, YList);

pos = res(strcmp(res.xname, 'Pos'), :);
neg = res(strcmp(res.xname, 'Neg'), :);
assert(isequal(pos.yname, neg.yname), 'Pos/Neg rows are not aligned by yname');
RES = table(pos.yname, pos.std_beta, pos.t, pos.p, pos.DF, neg.std_beta, neg.t, neg.p, ...
    'VariableNames', {'idp','pos_beta','pos_t','pos_p','df','neg_beta','neg_t','neg_p'});

% metric family annotation + Bonferroni within family
RES.class = repmat({'other'}, height(RES), 1);
pat = {'WMHyperInt','white_matter_hyperintensity'; 'GWC','grey_white_contrast'; ...
       'Thickness','cortical_thickness'; 'Area_','cortical_area'; ...
       '^Vol_.*Cort|^Vol_.*lh|^Vol_.*rh','cortical_volume'; ...
       '^FA_','FA'; '^ICVF_','ICVF'; '^ISOVF_','ISOVF'; '^MD_','MD'; ...
       '^MO_','MO'; '^OD_','OD'; '^L1_','L1'; '^L2_','L2'; '^L3_','L3'};
for p = 1:size(pat, 1)
    hit = ~cellfun(@isempty, regexp(RES.idp, pat{p,1}, 'once'));
    RES.class(hit) = {pat{p,2}};
end
RES.pos_p_bonf = ones(height(RES), 1);
RES.neg_p_bonf = ones(height(RES), 1);
cls = unique(RES.class);
for c = 1:numel(cls)
    k = strcmp(RES.class, cls{c});
    RES.pos_p_bonf(k) = min(RES.pos_p(k) * sum(k), 1);
    RES.neg_p_bonf(k) = min(RES.neg_p(k) * sum(k), 1);
end
writetable(RES, fullfile(outdir, 'SM_T5_BrainWES.csv'));
writetable(RES(RES.pos_p_bonf < 0.05 | RES.neg_p_bonf < 0.05, :), ...
           fullfile(outdir, 'structure_hits.csv'));

fid = fopen(fullfile(outdir, 'bonferroni_summary.txt'), 'w');
fprintf(fid, 'IDPs tested: %d (N = %d)\n\n', height(RES), height(T));
for c = 1:numel(cls)
    k = strcmp(RES.class, cls{c});
    fprintf(fid, '%-30s n=%3d  Vpos hits=%2d  Vneg hits=%2d\n', cls{c}, sum(k), ...
        sum(RES.pos_p_bonf(k) < 0.05), sum(RES.neg_p_bonf(k) < 0.05));
end
fclose(fid);
type(fullfile(outdir, 'bonferroni_summary.txt'));
fprintf('S4 done -> %s\n', outdir);
end


%% ================== SECTION 5 · GWAS (PLINK2, per chromosome) ===========
% Phenotype file comes from S3; genotype input and filters as in S0.
% OUTPUT: CFG.res/gwas/gwas.{Pos,Neg}.glm.linear.gz + gwas_qc.txt
if ~ismember('S5', SKIP)

outdir = fullfile(CFG.res, 'gwas');
if ~exist(outdir, 'dir'); mkdir(outdir); end
phenofile = fullfile(CFG.res, 'phenotypes', 'GWAS_pheno_PosNeg.txt');
assert(exist(phenofile, 'file') == 2, 'run SECTION 3 first');

if isempty(gcp('nocreate')); parpool(min(CFG.n_workers, numel(CFG.gwas_chr))); end
parfor ci = 1:numel(CFG.gwas_chr)
    chr = CFG.gwas_chr(ci);
    bfile = sprintf('%s%d%s', CFG.bfile_prefix, chr, CFG.bfile_suffix);
    out   = fullfile(outdir, sprintf('chr%d', chr));
    cmd = sprintf(['"%s" --bfile "%s" --keep "%s" --maf %g --geno %g --hwe %g ' ...
                   '--threads %d --glm hide-covar --pheno "%s" --pheno-name Pos,Neg ' ...
                   '--covar "%s" --covar-name %s --covar-variance-standardize --out "%s"'], ...
                  CFG.plink2, bfile, CFG.gene_keep, CFG.gwas_maf, CFG.gwas_geno, ...
                  CFG.gwas_hwe, CFG.plink_threads, phenofile, CFG.gene_cov, ...
                  CFG.gwas_covar, out);
    fprintf('chr%d ...\n', chr);
    [st, msg] = system(cmd);
    if st ~= 0; error('PLINK2 chr%d failed:\n%s\n%s', chr, cmd, msg); end
end

for ph = {'Pos','Neg'}
    p  = ph{1};
    fid = fopen(fullfile(outdir, sprintf('gwas.%s.glm.linear', p)), 'w');
    fwrite(fid, sprintf(['CHR\tPOS\tID\tREF\tALT\tPROVISIONAL_REF\tA1\tOMITTED\t' ...
                         'A1_FREQ\tTEST\tOBS_CT\tBETA\tSE\tT_STAT\tP\tERRCODE\n']));
    for ci = 1:numel(CFG.gwas_chr)
        f = fullfile(outdir, sprintf('chr%d.%s.glm.linear', CFG.gwas_chr(ci), p));
        if ~exist(f, 'file'); warning('missing %s', f); continue; end
        txt = fileread(f);  nl = find(txt == newline, 1);
        fwrite(fid, txt(nl+1:end));
    end
    fclose(fid);
    gzip(fullfile(outdir, sprintf('gwas.%s.glm.linear', p)));
    fprintf('S5 merged gwas.%s.glm.linear.gz\n', p);
end

fid = fopen(fullfile(outdir, 'gwas_qc.txt'), 'w');
for ph = {'Pos','Neg'}
    p = ph{1};
    f = fullfile(outdir, sprintf('gwas.%s.glm.linear', p));
    if ~exist(f, 'file'); continue; end
    D = readtable(f, 'FileType', 'text', 'Delimiter', '\t', 'CommentStyle', '#');
    chi2 = D.T_STAT .^ 2;
    [pmin, imin] = min(D.P);
    fprintf(fid, '== %s\nSNPs: %d\nOBS_CT median/max: %d/%d\nlambda_GC: %.4f\n', p, ...
        height(D), median(D.OBS_CT,'omitnan'), max(D.OBS_CT), ...
        median(chi2,'omitnan')/0.4549);
    fprintf(fid, 'p<5e-8: %d   p<5e-6: %d\nlead: %s chr%d:%d beta=%.4f t=%.3f p=%.3e\n\n', ...
        sum(D.P<5e-8), sum(D.P<5e-6), D.ID{imin}, D.CHR(imin), D.POS(imin), ...
        D.BETA(imin), D.T_STAT(imin), pmin);
end
fclose(fid);
type(fullfile(outdir, 'gwas_qc.txt'));
end


%% =============== SECTION 6 · GWAS POST-PROCESS (FUMA / LDSC) ============
if ~ismember('S6', SKIP)

outdir = fullfile(CFG.res, 'gwas');
hits = table();
for ph = {'Pos','Neg'}
    p = ph{1};
    f = fullfile(outdir, sprintf('gwas.%s.glm.linear.gz', p));
    assert(exist(f, 'file') == 2, 'run SECTION 5 first: %s', f);
    fread_path = f;
    if strcmp(f(end-2:end), '.gz'); tmp = gunzip(f, tempdir); fread_path = tmp{1}; end
    D = readtable(fread_path, 'FileType', 'text', 'Delimiter', '\t', 'CommentStyle', '#');
    D = D(strlength(string(D.REF)) == 1 & strlength(string(D.ALT)) == 1, :);
    D = D(~isnan(D.P) & D.P > 0 & D.P <= 1, :);

    F = table(D.ID, D.CHR, D.POS, D.ALT, D.REF, D.P, D.T_STAT, D.BETA, D.SE, ...
        'VariableNames', {'rsID','CHR','pos','A1','A2','P','T_STAT','Beta','SE'});
    writetable(F, fullfile(outdir, sprintf('fuma_V%s.txt', p)), 'Delimiter', '\t', 'FileType', 'text');

    N = median(D.OBS_CT, 'omitnan');
    L = table(D.ID, D.ALT, D.REF, repmat(N, height(D), 1), D.T_STAT, D.P, ...
        'VariableNames', {'SNP','A1','A2','N','Z','P'});
    writetable(L, fullfile(outdir, sprintf('ldsc_V%s.sumstats', p)), 'Delimiter', '\t', 'FileType', 'text');

    sig = D(D.P < 5e-8, :);
    if ~isempty(sig)
        [~, idx] = sort(sig.P); sig = sig(idx, :);
        hits = [hits; table(repmat({p}, height(sig), 1), sig.CHR, sig.POS, sig.ID, ...
            sig.BETA, sig.SE, sig.T_STAT, sig.P, 'VariableNames', ...
            {'trait','chr','pos','snp','beta','se','t','p'})]; %#ok<AGROW>
    end
    fprintf('S6 %s: %d SNPs | median N = %d | p<5e-8: %d | p<5e-6: %d\n', ...
        p, height(D), N, sum(D.P < 5e-8), sum(D.P < 5e-6));
end
if ~isempty(hits); writetable(hits, fullfile(outdir, 'gwas_hits.csv')); end
fprintf('S6 done -> %s\n', outdir);
end


%% ================= SECTION 7 · APOE4 / AD-PRS / DEMENTIA ================
if ~ismember('S7', SKIP)

outdir = fullfile(CFG.res, 'genetics');
if ~exist(outdir, 'dir'); mkdir(outdir); end

P = load(fullfile(CFG.res, 'phenotypes', 'UKB_phenotypes.mat'), 'T', 'PN');
T = innerjoin(P.T(:, [{'eid'}, CFG.age_covar, {'Centre_0_0'}]), P.PN);

gc = readtable(CFG.gene_cov, 'Delimiter', '\t', 'TreatAsEmpty', 'NA');
gc = gc(:, [{'IID'}, arrayfun(@(k) sprintf('PC%d', k), 1:10, 'UniformOutput', false)]);
gc.Properties.VariableNames{1} = 'eid';
apoe = readtable(CFG.apoe4, 'Delimiter', ',', 'TreatAsEmpty', 'NA');
apoe = apoe(:, {'eid','APOE4_dosage'});
prs  = readtable(CFG.prs);
prs  = prs(:, {'eid','alzheimer_s_disease_AD'});
T = innerjoin(innerjoin(innerjoin(T, gc), apoe), prs);
T.AgeAttend_2_0_sq = T.AgeAttend_2_0 .^ 2;
fprintf('S7: N with APOE4 + PRS = %d\n', height(T));

COVARS = [CFG.age_covar, {'AgeAttend_2_0_sq'}, ...
          arrayfun(@(k) sprintf('PC%d', k), 1:10, 'UniformOutput', false)];
COVARS = COVARS(cellfun(@(c) ismember(c, T.Properties.VariableNames), COVARS));
% drop covariates that are constant in this subsample: standardising a constant
% divides by zero, which is what turned every APOE model into NaN before
is_const = cellfun(@(c) std(double(T.(c)), 'omitnan') == 0, COVARS);
if any(is_const)
    fprintf('S7: dropping %d constant covariate(s): %s\n', sum(is_const), ...
        strjoin(COVARS(is_const), ', '));
end
COVARS = COVARS(~is_const);
covFormula = strjoin([COVARS, {'(1|Centre_0_0)'}], '+');

% ---- 7.1 APOE4 dosage (+ AD PRS by default) --------------------------
switch CFG.prs_mode
    case 'all'
        prsNames = setdiff(prs.Properties.VariableNames, {'eid'}, 'stable');
    otherwise
        prsNames = intersect(CFG.prs_targets, prs.Properties.VariableNames);
end
fprintf('S7: %d polygenic score(s) in %s mode + APOE4\n', numel(prsNames), CFG.prs_mode);
res = LMM_with_EffectSizes_Full(T, covFormula, [{'APOE4_dosage'}, prsNames'], {'Pos','Neg'});
sd_apoe = std(apoe.APOE4_dosage, 'omitnan');
res.beta_per_allele = nan(height(res), 1);
k = strcmp(res.xname, 'APOE4_dosage');
res.beta_per_allele(k) = res.std_beta(k) .* sd_apoe;      % back to per-allele scale
writetable(res, fullfile(outdir, 'APOE4_ADPRS_VposNeg.csv'));
if strcmp(CFG.prs_mode, 'all')
    writetable(res, fullfile(outdir, 'PRS_VposNeg.csv'));   % supplementary screen
end
disp(res);

% ---- 7.2 the 15 AD variants -------------------------------------------
ad = readtable(CFG.ad_genes, 'Delimiter', ',', 'TreatAsEmpty', 'NA');
vn = setdiff(ad.Properties.VariableNames, {'FID','eid','PAT','MAT','SEX','PHENOTYPE'}, 'stable');
T2 = innerjoin(T, ad(:, [{'eid'}, vn]));
vres = LMM_with_EffectSizes_Full(T2, covFormula, vn, {'Pos','Neg'});
vres.p_bonf = min(vres.p * height(vres), 1);
writetable(vres, fullfile(outdir, 'ADvariants_VposNeg.csv'));

% ---- 7.3 dementia status ----------------------------------------------
if exist(CFG.dementia, 'file')
    dem = readtable(CFG.dementia, 'TreatAsEmpty', 'NA');
    T3 = innerjoin(T, dem);
    dres = LMM_with_EffectSizes_Full(T3, covFormula, {'DementiaState'}, {'Pos','Neg'});
    writetable(dres, fullfile(outdir, 'AD_dementia_VposNeg.csv'));
    disp(dres);
else
    warning('UKB_Dementia.csv not found (%s)', CFG.dementia);
end
fprintf('S7 done -> %s\n', outdir);
end


%% ==================== SECTION 8 · ADNI3 VALIDATION =====================
% Reads the precomputed ADNI scores (ADNI3Pos / ADNI3Neg, 903 sessions from
% 721 participants) and the QC table from ukb_variability_workspace_20241205.mat.
%
% Three things were wrong in the first pass and are fixed here:
%   1. the QC table carries ADNI stage labels (CN, SMC, EMCI, MCI, LMCI, AD),
%      not the three diagnostic groups -> EMCI/LMCI/MCI are collapsed to MCI,
%      SMC is reported separately and excluded from the 3-group contrast;
%   2. the Age column of that table is not age (values in the 10^4 range) ->
%      age is taken from the ADNI tabular dump (ADNI3_with_PET_9_03_2024.csv);
%   3. a linear trend across CN -> MCI -> AD is tested in addition to the two
%      dummy contrasts, so a non-monotonic pattern cannot be mistaken for a
%      graded one.
%
% OUTPUT  CFG.res/adni/{ADNI3_group_summary.csv, ADNI3_group_LMM.csv,
%                       ADNI3_trend.csv, ADNI3_variability_subject.csv}
if ~ismember('S8', SKIP)

outdir = fullfile(CFG.res, 'adni');
if ~exist(outdir, 'dir'); mkdir(outdir); end
assert(exist(CFG.workspace_adni, 'file') == 2, 'missing %s', CFG.workspace_adni);

% ---- 8.1 scores and QC table ------------------------------------------
S = load(CFG.workspace_adni, 'ADNI3Pos','ADNI3Neg','ADNI3_fMRI_data_qc_group');
G = S.ADNI3_fMRI_data_qc_group;
assert(numel(S.ADNI3Pos) == height(G), ...
    'ADNI3Pos (%d) and the QC table (%d) are not row-aligned', numel(S.ADNI3Pos), height(G));

A = table(string(G.PTID), string(G.Group), double(S.ADNI3Pos), double(S.ADNI3Neg), ...
          G.mean_fd, double(G.MB), ...
          'VariableNames', {'PTID','Stage','Pos','Neg','mean_fd','MB'});
A = A(~isnan(A.Pos) & ~isnan(A.Neg), :);

% ---- 8.2 age and sex from the ADNI tabular dump -----------------------
demoFile = '/home1/zhangjie/ZJLab/ADNI_Project/data/tabular_data/original/ADNI3_with_PET_9_03_2024.csv';
if exist(demoFile, 'file')
    DEM = readtable(demoFile, 'Delimiter', ',', 'TreatAsEmpty', {'NA',''});
    dem = table(string(DEM.Subject), DEM.Age, string(DEM.Sex), ...
        'VariableNames', {'PTID','Age','SexChar'});
    dem = dem(~isnan(dem.Age), :);
    [~, iu] = unique(dem.PTID, 'stable');          % one row per participant
    dem = dem(iu, :);
    dem.Sex = double(dem.SexChar == "M") + 1;      % 1 = F, 2 = M (as in UKB coding)
    A = innerjoin(A, dem(:, {'PTID','Age','Sex'}));
    fprintf('S8: age/sex merged for %d / %d sessions\n', height(A), height(G));
else
    warning('ADNI demographics not found (%s); models will not adjust for age', demoFile);
    A.Age = NaN;  A.Sex = NaN;
end

% ---- 8.3 collapse ADNI stages to CN / MCI / AD ------------------------
st = A.Stage;
st(ismember(st, ["EMCI","LMCI","MCI"])) = "MCI";
n_smc = sum(st == "SMC");
A = A(st == "CN" | st == "MCI" | st == "AD", :);
A.Group3 = categorical(A.Stage);
A.GroupOrd = double(A.Group3 == "MCI") + 2 * double(A.Group3 == "AD");   % 0/1/2
A.MCIvCN = double(A.Group3 == "MCI");
A.ADvCN  = double(A.Group3 == "AD");
fprintf('S8: %d sessions used (CN %d / MCI %d / AD %d); %d SMC sessions excluded\n', ...
    height(A), sum(A.Group3=="CN"), sum(A.Group3=="MCI"), sum(A.Group3=="AD"), n_smc);
writetable(A, fullfile(outdir, 'ADNI3_variability_subject.csv'));

% ---- 8.4 group summary (Table 1) --------------------------------------
grp = string(A.Group3);
[ug, ~, gi] = unique(grp, 'stable');
gstat = table();
for k = 1:numel(ug)
    idx = (gi == k);
    gstat = [gstat; table(ug(k), sum(idx), ...
        mean(A.Pos(idx),'omitnan'), std(A.Pos(idx),'omitnan'), ...
        mean(A.Neg(idx),'omitnan'), std(A.Neg(idx),'omitnan'), ...
        mean(A.Age(idx),'omitnan'), std(A.Age(idx),'omitnan'), ...
        sum(A.Sex(idx)==1,'omitnan'), ...
        'VariableNames', {'Group','N','Pos_mean','Pos_sd','Neg_mean','Neg_sd', ...
                          'Age_mean','Age_sd','n_female'})]; %#ok<AGROW>
end
writetable(gstat, fullfile(outdir, 'ADNI3_group_summary.csv'));
disp(gstat);

% ---- 8.5 contrasts: two dummies + linear trend ------------------------
COV = 'Age + Sex + mean_fd + MB';
res = LMM_with_EffectSizes_Full(A, COV, {'MCIvCN','ADvCN'}, {'Pos','Neg'});
res.p_bonf = min(res.p * height(res), 1);
writetable(res, fullfile(outdir, 'ADNI3_group_LMM.csv'));
disp(res);

% per-step trend (CN -> MCI -> AD), one model per score
tr = table();
for y = {'Pos','Neg'}
    d = A(~isnan(A.Age) & ~isnan(A.Sex), :);
    m = fitlme(d, sprintf('%s ~ GroupOrd + Age + Sex + mean_fd + MB + (1|PTID)', y{1}));
    cf = m.Coefficients;  k = strcmp(cf.Name, 'GroupOrd');
    tr = [tr; table({y{1}}, cf.Estimate(k), cf.SE(k), cf.tStat(k), cf.pValue(k), height(d), ...
        'VariableNames', {'score','beta_per_step','se','t','p','n'})]; %#ok<AGROW>
end
writetable(tr, fullfile(outdir, 'ADNI3_trend.csv'));
disp(tr);

fprintf('S8 done -> %s\n', outdir);
end


%% ==================== SECTION 9 · PWAS (plasma proteins) ================
% Protein-wide association of Vpos and Vneg, moved here from R so that every
% association model in the paper is fitted the same way.
%
% INPUT  data/protein/UKB_Protein_BL_withCov.csv
%          52,698 rows x 2,927 columns:
%            eid, batch, fastingtime_0_0, bloodsample_date_0_0, ProteinNum_0_0,
%            PlateID_0_0, WellID_0_0, then 2,920 Olink assays (NPX)
%        results_pipeline/phenotypes/UKB_phenotypes.mat  (T, PN)
%
% MODEL  NPX ~ Pos + Neg + Sex + Age + Race + TIV + batch + fasting time
%              + (1|Centre) + (1|Plate)
%        Both exposures in one model, so each is adjusted for the other; this
%        is why the Vpos and Vneg degrees of freedom are identical.
%
% FILTER Only assays with >= 90% coverage in the imaging subsample are tested
%        (1,460 of 2,920 in practice), which is what makes the Bonferroni
%        threshold 0.05/1458 = 3.43e-5 rather than 0.05/2920.
%
% OUTPUT results_pipeline/proteomics/SM_T8_PWAS.csv, pwas_summary.txt
if ~ismember('S9', SKIP)

outdir = fullfile(CFG.res, 'proteomics');
if ~exist(outdir, 'dir'); mkdir(outdir); end
t_all = tic;

% ---- 9.1 restrict the 1.1 GB protein file to the imaging participants --
P = load(fullfile(CFG.res, 'phenotypes', 'UKB_phenotypes.mat'), 'T', 'PN');
PN = P.PN;
eidfile = fullfile(outdir, 'eid_keep.txt');
writetable(table(PN.eid, 'VariableNames', {'eid'}), eidfile, ...
           'WriteVariableNames', false);

subset = fullfile(outdir, 'protein_subset.csv');
protfile = fullfile(CFG.data, 'protein', 'UKB_Protein_BL_withCov.csv');
assert(exist(protfile, 'file') == 2, 'protein file not found: %s', protfile);
% awk keeps the header and only the rows whose eid is in the phenotype table
cmd = sprintf(['awk -F, ''NR==FNR{if(FNR>1)e[$1]=1; next} ' ...
               'FNR==1{print; next} ($1 in e){print}'' %s %s > %s'], ...
              eidfile, protfile, subset);
[st, msg] = system(cmd);
assert(st == 0, 'awk subsetting failed:\n%s\n%s', cmd, msg);
dsub = dir(subset);                       % R2018b cannot index a function result
fprintf('S9: protein subset written (%.0f MB)\n', dsub.bytes/1e6);

% ---- 9.2 read the subset ----------------------------------------------
% The first 7 columns are NOT all numeric:
%   eid           1000187
%   batch         "2"            (quoted)
%   fastingtime   3
%   bloodsample_date  2010-07-08 (date string)
%   ProteinNum    1461
%   PlateID       "890000000061" (quoted)
%   WellID        "B01"          (alphanumeric)
% and missing protein values are the literal string NA, not an empty field.
% Reading everything as %f therefore fails on the second data row and returns a
% single line. Read the 7 metadata columns as %s, the assays as %f, and tell
% textscan that NA means missing.
fid = fopen(subset, 'r');  hdr = fgetl(fid);  fclose(fid);
rawNames = strtrim(strrep(strsplit(hdr, ','), '"', ''));
assert(strcmp(rawNames{1}, 'eid'), 'unexpected first column: %s', rawNames{1});
nCol   = numel(rawNames);
nMeta  = 7;
META   = rawNames(1:nMeta);
ASSAY  = rawNames(nMeta+1:end);
fmt = [repmat('%s', 1, nMeta), repmat('%f', 1, numel(ASSAY))];

fid = fopen(subset, 'r');
C = textscan(fid, fmt, 'Delimiter', ',', 'HeaderLines', 1, ...
             'TreatAsEmpty', {'NA'}, 'CollectOutput', true);
fclose(fid);
metaStr = C{1};                 % n x 7 cell of char
M       = C{2};                 % n x 2920 double
assert(size(M, 2) == numel(ASSAY), ...
    'expected %d assay columns, got %d', numel(ASSAY), size(M, 2));
fprintf('S9: read %d rows x %d assays\n', size(M, 1), size(M, 2));

% strip the quotes from the metadata strings, convert the numeric ones
unq = @(c) strrep(c, '"', '');
DS = table(str2double(unq(metaStr(:,1))), ...        % eid
           str2double(unq(metaStr(:,2))), ...        % batch
           str2double(unq(metaStr(:,3))), ...        % fastingtime_0_0
           unq(metaStr(:,4)), ...                    % bloodsample_date_0_0
           str2double(unq(metaStr(:,5))), ...        % ProteinNum_0_0
           str2double(unq(metaStr(:,6))), ...        % PlateID_0_0
           unq(metaStr(:,7)), ...                    % WellID_0_0
           'VariableNames', matlab.lang.makeValidName(META));
DS = [DS, array2table(M, 'VariableNames', matlab.lang.makeValidName(ASSAY))];
PROT = DS.Properties.VariableNames(nMeta+1:end);

% coverage filter
covg = mean(~isnan(M), 1);
keep = PROT(covg >= 0.9);
fprintf('S9: %d assays with >=90%% coverage (of %d)\n', numel(keep), numel(PROT));

% ---- 9.3 assemble the model table -------------------------------------
D = DS(:, [{'eid','batch','fastingtime_0_0','PlateID_0_0'}, keep]);
D = innerjoin(D, PN);
T = P.T(:, intersect({'eid','Sex_0_0','AgeAttend_2_0','Race_1','Race_2', ...
                      'Race_3','Race_4','HeadMotion_2_0','SNR_2_0', ...
                      'Vol_WB_TIV_2_0','Centre_0_0'}, ...
                      P.T.Properties.VariableNames));
missing_cov = setdiff({'Sex_0_0','AgeAttend_2_0','HeadMotion_2_0','SNR_2_0', ...
                       'Vol_WB_TIV_2_0','Centre_0_0'}, T.Properties.VariableNames);
assert(isempty(missing_cov), 'S9: missing covariates in P.T: %s', strjoin(missing_cov, ', '));
D = innerjoin(D, T);
D.Pos = zscore(D.Pos);  D.Neg = zscore(D.Neg);
fprintf('S9: model table %d x %d\n', height(D), width(D));

% ---- 9.4 one tidy table for all proteins ------------------------------
% every association model in this paper includes head motion and SNR
covFormula = strjoin({'Sex_0_0','AgeAttend_2_0','Race_1','Race_2','Race_3','Race_4', ...
                      'HeadMotion_2_0','SNR_2_0','Vol_WB_TIV_2_0', ...
                      'batch','fastingtime_0_0', ...
                      '(1|Centre_0_0)','(1|PlateID_0_0)'}, '+');
% fail fast: LMM_with_EffectSizes_Full swallows fit errors and returns NaN, so
% run one model first and surface the message if anything is wrong
try
    probe = LMM_with_EffectSizes_Full(D, covFormula, {'Pos'}, keep(1));
    assert(~isnan(probe.t(1)), 'the probe model returned NaN');
    fprintf('S9: probe model ok (t = %.2f, DF = %d)\n', probe.t(1), round(probe.DF(1)));
catch ME
    error('S9:model', ['the first protein model failed: %s\n' ...
          'check that every covariate in the formula exists in D and that ' ...
          'height(D) is several thousand'], ME.message);
end

res = LMM_with_EffectSizes_Full(D, covFormula, {'Pos','Neg'}, keep);
fprintf('S9: %d models in %.1f min\n', height(res), toc(t_all)/60);
if all(isnan(res.t))
    error('S9:allnan', 'every model returned NaN -- see the probe model above');
end

% ---- 9.5 reshape to one row per protein -------------------------------
pos = res(strcmp(res.xname, 'Pos'), :);
neg = res(strcmp(res.xname, 'Neg'), :);
assert(isequal(pos.yname, neg.yname), 'Pos/Neg rows are not aligned by yname');
n_tested = height(pos);
RES = table(pos.yname, pos.std_beta, pos.t, pos.DF, pos.p, ...
            neg.std_beta, neg.t, neg.DF, neg.p, ...
    'VariableNames', {'protein','pos_beta','pos_t','pos_df','pos_p', ...
                      'neg_beta','neg_t','neg_df','neg_p'});
RES.pos_p_bonf = min(RES.pos_p * n_tested, 1);
RES.neg_p_bonf = min(RES.neg_p * n_tested, 1);
RES = sortrows(RES, 'pos_p');
writetable(RES, fullfile(outdir, 'SM_T8_PWAS.csv'));

% ---- 9.6 summary ------------------------------------------------------
fid = fopen(fullfile(outdir, 'pwas_summary.txt'), 'w');
fprintf(fid, 'proteins tested: %d\nBonferroni threshold: %.3e\n\n', n_tested, 0.05/n_tested);
fprintf(fid, 'Top 10 for Vpos:\n');
for i = 1:min(10, height(RES))
    fprintf(fid, '  %-12s beta=%+.4f t=%+.2f df=%d p=%.3e\n', RES.protein{i}, ...
        RES.pos_beta(i), RES.pos_t(i), round(RES.pos_df(i)), RES.pos_p(i));
end
neg_sorted = sortrows(RES, 'neg_p');
fprintf(fid, '\nTop 10 for Vneg:\n');
for i = 1:min(10, height(neg_sorted))
    fprintf(fid, '  %-12s beta=%+.4f t=%+.2f df=%d p=%.3e\n', neg_sorted.protein{i}, ...
        neg_sorted.neg_beta(i), neg_sorted.neg_t(i), round(neg_sorted.neg_df(i)), ...
        neg_sorted.neg_p(i));
end
fprintf(fid, '\nsurviving Bonferroni - Vpos: %d, Vneg: %d\n', ...
    sum(RES.pos_p < 0.05/n_tested), sum(RES.neg_p < 0.05/n_tested));
fclose(fid);
type(fullfile(outdir, 'pwas_summary.txt'));
fprintf('S9 done -> %s\n', outdir);
end
