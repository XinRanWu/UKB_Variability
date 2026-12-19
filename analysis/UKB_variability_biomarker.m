%% =========================================================================
%  UKB_variability_biomarker.m   (SCRIPT - run cell by cell)
%
%  Association between the 453 blood biomarkers (instance 0) and regional
%  variability summarised at the level of the Yeo 7 networks (+ Vpos / Vneg).
%
%  Model (same covariates as the main analysis, plus age and age gap):
%      variability_network ~ biomarker + age + age^2 + age gap + sex + BMI
%                            + head motion + race + TIV + (1|centre)
%  Every biomarker is tested against every network, and the resulting
%  t / p values are FDR-corrected with Benjamini-Hochberg before plotting.
%
%  NOTES
%    * UKB_Biomarker_0_0.csv is TAB delimited (not comma).
%    * the 7 networks are built here from the 360 parcels and Yeo7MMP, so no
%      external brain_data_7n table is needed.
%    * no plotVolcano helper is required: the volcano is drawn inline.
%
%  OUTPUT results_pipeline/biomarker/
%      biomarker_results_7n.csv      tidy table (xname, yname, t, p, ...)
%      biomarker_results_fdr.csv     with q values and the FDR threshold
%      volcano_V7n.pdf/.png          one panel per network
%      volcano_PosNeg.pdf/.png       Vpos and Vneg
% =========================================================================

%% ------------------------------------------------------------------ 1. setup
proj = '/home1/zhangjie/ZJLab/UKBiobank_Project/project/Variability_Aging';
tab  = '/home1/zhangjie/ZJLab/UKBiobank_Project/data/table';
outdir = fullfile(proj, 'results_pipeline', 'biomarker');
if ~exist(outdir, 'dir'); mkdir(outdir); end

addpath(genpath('/home1/zhangjie/DataAnalysis/wxr_toolbox/toolbox_matlab/WU_LabsTools'));

fd_max = 0.2;
Yeo7Color = [120 18 134; 70 130 180; 0 118 14; 196 58 250; 220 248 164; 230 148 34; 205 62 78] ./ 255;
Yeo7Names = {'Visual','Somatomotor','DorsalAttention','VentralAttention','Limbic','Frontoparietal','Default'};

%% --------------------------------------------------- 2. brain side (networks)
S = load(fullfile(proj, 'ukb_behaviour_variables.mat'), 'UKB_BrainXY', 'Yeo7MMP', 'Y360p_PosNeg');
T  = S.UKB_BrainXY;                 % eid + covariates + roi_001..roi_360
Yeo = S.Yeo7MMP(:);                 % 360 x 1, values 1..7
assert(numel(Yeo) == 360, 'Yeo7MMP must have 360 entries');

roi_names = arrayfun(@(k) sprintf('roi_%03d', k), 1:360, 'UniformOutput', false);
roi_names = roi_names(ismember(roi_names, T.Properties.VariableNames));
R = T{:, roi_names};                % n x 360 variability

V7 = nan(height(T), 7);
for k = 1:7
    V7(:, k) = mean(R(:, Yeo == k), 2, 'omitnan');
end
V7 = array2table(V7, 'VariableNames', arrayfun(@(k) sprintf('V7n_%d', k), 1:7, 'UniformOutput', false));
% eid comes from T below; do NOT add it to V7 as well (duplicate name error)
T7 = [T(:, {'eid','AgeAttend_0_0','AgeAttend_2_0','Sex_0_0','BMI_2_0','HeadMotion_2_0', ...
            'Race_1','Race_2','Race_3','Race_4','Vol_WB_TIV_2_0','Centre_0_0'}) V7];

% Pos / Neg from the published scores
PN = S.Y360p_PosNeg;
if ~any(strcmp(PN.Properties.VariableNames, 'eid'))
    PN.Properties.VariableNames{1} = 'eid';
end
PN.eid = double(PN.eid);
T7 = innerjoin(T7, PN(:, {'eid','Pos','Neg'}));
T7.AgeGap = T7.AgeAttend_2_0 - T7.AgeAttend_0_0;
T7 = T7(T7.HeadMotion_2_0 <= fd_max, :);
fprintf('brain table: %d subjects x 7 networks\n', height(T7));

%% ------------------------------------------------------- 3. biomarker table
F = fullfile(tab, 'UKB_Biomarker_0_0.csv');
% detectImportOptions in R2018b has no TreatAsEmpty option, so read directly.
% The file is TAB delimited and uses "NA" for missing values.
B = readtable(F, 'Delimiter', '\t', 'TreatAsEmpty', {'NA', ''}, ...
              'ReadVariableNames', true);
if ~any(strcmp(B.Properties.VariableNames, 'eid'))
    B.Properties.VariableNames{1} = 'eid';
end
B.eid = double(B.eid);
XList = setdiff(B.Properties.VariableNames, {'eid'}, 'stable');
fprintf('biomarkers: %d columns, %d subjects\n', numel(XList), height(B));

% keep numeric biomarker columns only
isnum = varfun(@isnumeric, B, 'OutputFormat', 'uniform');
isnum(1) = false;                       % eid
XList = B.Properties.VariableNames(isnum);
fprintf('numeric biomarkers kept: %d\n', numel(XList));

%% ------------------------------------------------------- 4. join and model
D = innerjoin(T7, B(:, [{'eid'} XList]));
fprintf('analysis table: %d subjects\n', height(D));

YList7 = arrayfun(@(k) sprintf('V7n_%d', k), 1:7, 'UniformOutput', false)';
YListPN = {'Pos','Neg'};

formula = ['AgeAttend_2_0+AgeAttend_2_0_c2+AgeGap+Sex_0_0+BMI_2_0+HeadMotion_2_0+' ...
           'Race_1+Race_2+Race_3+Race_4+Vol_WB_TIV_2_0+(1|Centre_0_0)'];
D.AgeAttend_2_0_c2 = D.AgeAttend_2_0 .^ 2;

res7 = LMM_with_EffectSizes_Full(D, formula, XList, YList7);
resPN = LMM_with_EffectSizes_Full(D, formula, XList, YListPN);
res = [res7; resPN];
res(isnan(res.t), :) = [];
fprintf('models retained: %d (dropped %d with a failed fit)\n', height(res), ...
        numel(XList)*(numel(YList7)+numel(YListPN)) - height(res));

% tidy names: _0 suffix, _count, _pct
res.xname = strrep(res.xname, '_0', '');
res.xname = strrep(res.xname, '_count', '#');
res.xname = strrep(res.xname, '_pct', '%');
writetable(res, fullfile(outdir, 'biomarker_results_7n.csv'));

%% ------------------------------------------------------ 5. FDR + threshold
[~, ~, ~, q] = fdr_bh(res.p, 0.05);
res.q = q;
sig = res.q < 0.05;
p_thres = max(res.p(sig));
if isempty(p_thres), p_thres = 0.05; end
fprintf('FDR < 0.05: %d of %d tests; largest significant p = %.3g\n', sum(sig), height(res), p_thres);
writetable(res, fullfile(outdir, 'biomarker_results_fdr.csv'));

%% ------------------------------------------------------------ 6. volcano
% left: 7 networks (one colour per network, x = -log10 p, y = t)
% right: Vpos / Vneg
f1 = figure('Visible','off','Position',[100 100 1300 520]);

for k = 1:7
    subplot(2, 4, k); hold on
    r = res(strcmp(res.yname, sprintf('V7n_%d', k)), :);
    up = r.t > 0 & r.p < p_thres;  dn = r.t < 0 & r.p < p_thres;
    scatter(r.t(~up & ~dn), -log10(r.p(~up & ~dn)), 6, [0.7 0.7 0.7], 'filled');
    scatter(r.t(up), -log10(r.p(up)), 10, Yeo7Color(k, :), 'filled');
    scatter(r.t(dn), -log10(r.p(dn)), 10, Yeo7Color(k, :), 'filled');
    yline(-log10(p_thres), 'k--');
    xlabel('t'); ylabel('-log_{10}(p)');
    title(sprintf('%s', Yeo7Names{k}), 'FontSize', 9);
    box off; axis square
end

n_sig7 = sum(res.q < 0.05 & contains(res.yname, 'V7n'));
subplot(2, 4, [4 8]); axis off
text(0.05, 0.7, sprintf(['Biomarker vs 7-network variability\n\n' ...
     '%d biomarkers x 7 networks = %d tests\n' ...
     'FDR < 0.05: %d tests\n' ...
     'largest significant p = %.3g'], ...
     numel(XList), height(res7), n_sig7, p_thres), ...
     'FontSize', 10, 'VerticalAlignment', 'top');

sgtitle('Blood biomarkers and regional variability', 'FontWeight', 'bold');
print(f1, fullfile(outdir, 'volcano_V7n.pdf'), '-dpdf');
print(f1, fullfile(outdir, 'volcano_V7n.png'), '-dpng', '-r300');
close(f1);

f2 = figure('Visible','off','Position',[100 100 900 380]);
for j = 1:2
    subplot(1, 2, j); hold on
    nm = YListPN{j};
    r = res(strcmp(res.yname, nm), :);
    sig2 = r.p < p_thres;
    scatter(r.t(~sig2), -log10(r.p(~sig2)), 8, [0.7 0.7 0.7], 'filled');
    scatter(r.t(sig2), -log10(r.p(sig2)), 14, [0.8 0.2 0.2], 'filled');
    yline(-log10(p_thres), 'k--');
    xlabel('t'); ylabel('-log_{10}(p)');
    title(nm); box off; axis square
end
sgtitle('Blood biomarkers and Vpos / Vneg', 'FontWeight', 'bold');
print(f2, fullfile(outdir, 'volcano_PosNeg.pdf'), '-dpdf');
print(f2, fullfile(outdir, 'volcano_PosNeg.png'), '-dpng', '-r300');
close(f2);

fprintf('\nbiomarker analysis done -> %s\n', outdir);

% ------------------------------------------------------------- local function
function [h, crit_p, adj_ci_cvrg, adj_p] = fdr_bh(pvals, q)
% Benjamini-Hochberg FDR, standalone (no mafdr dependency)
p = pvals(:); n = numel(p);
[p_sorted, idx] = sort(p);
adj = p_sorted .* n ./ (1:n)';
adj = cummin(adj(end:-1:1)); adj = adj(end:-1:1);
adj_p = nan(n, 1); adj_p(idx) = min(adj, 1);
h = adj_p < q;
crit_p = max([0; p(adj_p < q)]);
adj_ci_cvrg = NaN;
end
