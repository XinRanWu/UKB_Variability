%% =========================================================================
%  UKB_variability_sensitivity_gsr.m   (SCRIPT - run cell by cell)
%
%  GSR sensitivity: main analysis data vs the global-signal-regressed data.
%
%  A = main analysis  : ukb_glasser_variability_2_0.mat      (age effect has both signs)
%  B = GSR sensitivity: ukb_glasser_variability_2_0_noGS.mat (every region declines, NO Vpos)
%  NOTE the file name is misleading: the *_noGS.mat matrix is the GLOBAL-SIGNAL-REGRESSED data.
%
%  Four parts:
%     1  mean similarity        Spearman r + spin test (perm_sphere_p)
%     2  individual similarity  per-subject Spearman rho across the 360 regions
%     3  age effect             region-wise LMM, same covariates as the main
%                               analysis, Bonferroni -> mask (360 x 1)
%     4  Pos / Neg              scores from the old and the new mask,
%                               4 x 4 correlation matrix
%
%  ORDER: load -> rename eIDs -> table -> head-motion QC -> analysis.
%  Both mats store the eID under fMRI_Glasser_eID_2_0, so it is renamed right
%  after each load; otherwise the second load silently overwrites the first.
% =========================================================================

%% ------------------------------------------------------------------ 1. paths
proj = '/home1/zhangjie/ZJLab/UKBiobank_Project/project/Variability_Aging';
outdir = fullfile(proj, 'results_pipeline', 'sensitivity');
if ~exist(outdir, 'dir'); mkdir(outdir); end

addpath(genpath('/home1/zhangjie/DataAnalysis/wxr_toolbox/toolbox_matlab/WU_LabsTools'));
addpath(genpath('/public/home/zhangjie/ZJLab/ZJLab_Toolset/rotate_parcellation-master'));

CT = readtable('/home1/zhangjie/ZJLab/UKBiobank_Project/data/table/UKB_BrainMRICov.txt', ...
               'Delimiter', ',', 'TreatAsEmpty', '');
fprintf('covariate table: %d x %d\n', height(CT), width(CT));

fd_max   = 0.2;
n_parcel = 360;
roi_names = array2table(zeros(1,n_parcel), 'VariableNames', ...
    arrayfun(@(k) sprintf('roi_%03d', k), 1:n_parcel, 'UniformOutput', false));
roi_names = roi_names.Properties.VariableNames;

%% ------------------------------------------------- 2. load + rename the eIDs
% ---- A: main analysis (the matrix behind UKB_BrainXY: age effect has both signs)
S = load(fullfile(proj, 'ukb_glasser_variability_2_0.mat'));
Y_main   = double(S.var_glasser_2_0);
eid_main = S.fMRI_Glasser_eID_2_0;      % renamed on purpose
clear S
fprintf('main : %d subjects x %d regions\n', size(Y_main,1), size(Y_main,2));

% ---- B: sensitivity (noGlobal: every region declines with age, see console)
S = load(fullfile(proj, 'ukb_glasser_variability_2_0_noGS.mat'));
Y_sens   = double(S.var_glasser_noGlobal);
eid_sens = S.fMRI_Glasser_eID_2_0;      % renamed on purpose
clear S
fprintf('GSR  : %d subjects x %d regions\n', size(Y_sens,1), size(Y_sens,2));

%% ------------------------------------------------ 3. tables + head-motion QC
T_main = array2table(Y_main, 'VariableNames', roi_names);
T_main.eid = double(eid_main);
T_main = movevars(T_main, 'eid', 'Before', 1);

T_sens = array2table(Y_sens, 'VariableNames', roi_names);
T_sens.eid = double(eid_sens);
T_sens = movevars(T_sens, 'eid', 'Before', 1);

keep_vars = {'eid','AgeAttend_2_0','Sex_0_0','HeadMotion_2_0','SNR_2_0', ...
             'Vol_WB_TIV_2_0','Centre_0_0','Race_1','Race_2','Race_3','Race_4'};
keep_vars = keep_vars(ismember(keep_vars, CT.Properties.VariableNames));
CTk = CT(:, keep_vars);
CTk.eid = double(CTk.eid);

T_main = innerjoin(T_main, CTk, 'Keys', 'eid');
T_sens = innerjoin(T_sens, CTk, 'Keys', 'eid');
fprintf('after covariate merge: main %d, sens %d\n', height(T_main), height(T_sens));

T_main = T_main(T_main.HeadMotion_2_0 <= fd_max, :);
T_sens = T_sens(T_sens.HeadMotion_2_0 <= fd_max, :);
fprintf('after FD <= %.2f mm: main %d, sens %d\n', fd_max, height(T_main), height(T_sens));

[common_eid, ia, ib] = intersect(T_main.eid, T_sens.eid);
A = T_main{ia, roi_names};     % main
B = T_sens{ib, roi_names};     % sensitivity (noGlobal)
fprintf('matched: %d subjects\n', numel(common_eid));

%% ============================================ 4. PART 1  mean similarity
load('/public/home/zhangjie/ZJLab/ZJLab_Toolset/rotate_parcellation-master/perm_centroid_info_HCPMMP1.mat', 'perm_id');
fprintf('perm_id: %s\n', mat2str(size(perm_id)));

x1 = mean(A, 1, 'omitnan')';    % group mean, no GSR  (main)
x2 = mean(B, 1, 'omitnan')';    % group mean, with GSR (sensitivity)

% Glasser maps here use the [181:360,1:180] order of UKB_DSFC_Repeat.m, which
% is the order perm_id assumes. Flip both vectors with the same permutation;
% comment this out if your matrices are stored in the plain 1:360 order.
flip_order = [181:360, 1:180];
x1s = x1(flip_order);
x2s = x2(flip_order);

r_mean = corr(x1s, x2s, 'Rows', 'pairwise', 'Type', 'spearman');
p_spin = perm_sphere_p(x1s, x2s, perm_id, 'spearman');
fprintf('mean similarity: rho = %.3f, spin p = %.4f\n', r_mean, p_spin);

f1 = figure('Visible','off','Position',[100 100 520 480]);
scatter(x1s, x2s, 22, [0.35 0.35 0.35], 'filled', 'MarkerFaceAlpha', 0.45); hold on
pp = polyfit(x1s, x2s, 1);
xx = linspace(min(x1s), max(x1s), 50);
plot(xx, polyval(pp, xx), 'k-', 'LineWidth', 1);
xlabel('variability, main'); ylabel('variability, with GSR');
title(sprintf('group-mean similarity\\nSpearman \\rho = %.3f, spin p = %.3f', r_mean, p_spin));
box off; axis square
print(f1, fullfile(outdir, 'sens_gsr_mean_similarity.pdf'), '-dpdf');
print(f1, fullfile(outdir, 'sens_gsr_mean_similarity.png'), '-dpng', '-r300');
close(f1);

%% ======================================= 5. PART 2  individual similarity
% Spearman across the 360 regions for every subject, vectorised: rank each
% row, then Pearson on the ranks, df = 358 for the p-value.
R1 = tiedrank(A')';
R2 = tiedrank(B')';
R1 = R1 - mean(R1, 2);
R2 = R2 - mean(R2, 2);
rho = sum(R1 .* R2, 2) ./ sqrt(sum(R1.^2, 2) .* sum(R2.^2, 2));
df  = n_parcel - 2;
tstat = rho .* sqrt(df ./ (1 - rho.^2));
p_subj = 2 * tcdf(-abs(tstat), df);

% subjects whose 360-region profile is constant (all-equal or all-NaN rows)
% give 0/0 -> NaN; drop them before summarising, otherwise median() is NaN
ok_sub = isfinite(rho) & isfinite(p_subj);
fprintf('dropped %d subjects with a degenerate profile (rho = NaN)\n', sum(~ok_sub));
rho    = rho(ok_sub);
p_subj = p_subj(ok_sub);
common_eid = common_eid(ok_sub);

med_rho = median(rho);
iqr_rho = quantile(rho, [0.25 0.75]);
frac_sig = mean(p_subj < 0.05);
fprintf('subject-level rho: median %.3f, IQR [%.3f, %.3f], n = %d\n', ...
        med_rho, iqr_rho(1), iqr_rho(2), numel(rho));
fprintf('subjects with p < 0.05: %d / %d (%.1f%%)\n', ...
        sum(p_subj < 0.05), numel(p_subj), 100*frac_sig);

f2 = figure('Visible','off','Position',[100 100 560 470]);
histogram(rho, 60, 'FaceColor', [0.17 0.37 0.54], 'EdgeColor', 'none'); hold on
if isfinite(med_rho), xline(med_rho, 'k-', 'LineWidth', 1); end
xline(0, 'r:', 'LineWidth', 0.8);
xlabel('Spearman \rho within subject (360 regions)'); ylabel('subjects');
title(sprintf('individual similarity: median \\rho = %.3f, %.1f%% of subjects p < 0.05', ...
              med_rho, 100*frac_sig));
box off
print(f2, fullfile(outdir, 'sens_gsr_subject_similarity.pdf'), '-dpdf');
print(f2, fullfile(outdir, 'sens_gsr_subject_similarity.png'), '-dpng', '-r300');
close(f2);

T_subj = table(common_eid(:), rho, p_subj, 'VariableNames', {'eid','rho','p'});
writetable(T_subj, fullfile(outdir, 'sens_gsr_subject_similarity.csv'));

%% ================================================= 6. PART 3  age effect
covFormula = ['Sex_0_0+HeadMotion_2_0+Race_1+Race_2+Race_3+Race_4' ...
              '+SNR_2_0+Vol_WB_TIV_2_0+AgeAttend_2_0+(1|Centre_0_0)'];

Tm = T_main;  Tm.eid = [];
res_main = LMM_with_EffectSizes_Full(Tm, covFormula, {'AgeAttend_2_0'}, roi_names);
res_main.p_bonf = min(res_main.p * n_parcel, 1);
res_main.mask = zeros(n_parcel, 1);
res_main.mask(res_main.p_bonf < 0.05 & res_main.t > 0) =  1;
res_main.mask(res_main.p_bonf < 0.05 & res_main.t < 0) = -1;
writetable(res_main, fullfile(outdir, 'sens_gsr_age_effect_main.csv'));
fprintf('main (no GSR) age map: %d Vpos / %d Vneg\n', ...
        sum(res_main.mask == 1), sum(res_main.mask == -1));

Ts = T_sens;  Ts.eid = [];
res_sens = LMM_with_EffectSizes_Full(Ts, covFormula, {'AgeAttend_2_0'}, roi_names);
res_sens.p_bonf = min(res_sens.p * n_parcel, 1);
res_sens.mask = zeros(n_parcel, 1);
res_sens.mask(res_sens.p_bonf < 0.05 & res_sens.t > 0) =  1;
res_sens.mask(res_sens.p_bonf < 0.05 & res_sens.t < 0) = -1;
writetable(res_sens, fullfile(outdir, 'sens_gsr_age_effect_sens.csv'));
fprintf('with GSR age map: %d Vpos / %d Vneg\n', ...
        sum(res_sens.mask == 1), sum(res_sens.mask == -1));

r_tmap = corr(res_main.t, res_sens.t, 'Rows', 'pairwise');
fprintf('r(age t, main vs with GSR) = %.3f\n', r_tmap);

f3 = figure('Visible','off','Position',[100 100 900 400]);
subplot(1,2,1)
scatter(res_main.t, res_sens.t, 26, [0.35 0.35 0.35], 'filled', 'MarkerFaceAlpha', 0.5); hold on
plot([-12 12], [-12 12], 'k-', 'LineWidth', 0.8);
xlabel('t, main'); ylabel('t, with GSR');
title(sprintf('age t-map agreement, r = %.3f', r_tmap)); box off; axis square
subplot(1,2,2)
histogram(res_main.t, 40, 'FaceColor', [0.17 0.37 0.54], 'FaceAlpha', 0.6, 'EdgeColor', 'none'); hold on
histogram(res_sens.t, 40, 'FaceColor', [0.62 0.76 0.86], 'FaceAlpha', 0.6, 'EdgeColor', 'none');
xlabel('age t'); ylabel('regions');
legend({'main','with GSR'}, 'box', 'off');
title('age t distribution'); box off
print(f3, fullfile(outdir, 'sens_gsr_age_effect.pdf'), '-dpdf');
print(f3, fullfile(outdir, 'sens_gsr_age_effect.png'), '-dpng', '-r300');
close(f3);

%% ============================================== 7. PART 4  Pos/Neg agreement
pos_main = mean(A(:, res_main.mask ==  1), 2, 'omitnan');
neg_main = mean(A(:, res_main.mask == -1), 2, 'omitnan');
pos_sens = mean(B(:, res_sens.mask ==  1), 2, 'omitnan');
neg_sens = mean(B(:, res_sens.mask == -1), 2, 'omitnan');

V = [pos_main, neg_main, pos_sens, neg_sens];
labels = {'Vpos (main)','Vneg (main)','Vpos (GSR)','Vneg (GSR)'};
vn = {'Vpos_main','Vneg_main','Vpos_GSR','Vneg_GSR'};
R4 = corr(V, 'Rows', 'pairwise');

f4 = figure('Visible','off','Position',[100 100 560 500]);
imagesc(R4, [-1 1]); axis square; colorbar
set(gca, 'XTick', 1:4, 'XTickLabel', labels, 'YTick', 1:4, 'YTickLabel', labels);
xtickangle(30)
for i = 1:4
    for j = 1:4
        if abs(R4(i,j)) > 0.5, tc = [1 1 1]; else, tc = [0 0 0]; end
        text(j, i, sprintf('%.2f', R4(i,j)), 'HorizontalAlignment','center', ...
             'Color', tc, 'FontSize', 9);
    end
end
colormap(parula)
title('Pos / Neg correlation across participants');
print(f4, fullfile(outdir, 'sens_gsr_posneg_4x4.pdf'), '-dpdf');
print(f4, fullfile(outdir, 'sens_gsr_posneg_4x4.png'), '-dpng', '-r300');
close(f4);

R4t = array2table(R4, 'VariableNames', vn);
disp(R4t);
writetable([table(string(labels'), 'VariableNames', {'score'}), R4t], ...
           fullfile(outdir, 'sens_gsr_posneg_4x4.csv'));

fprintf('\nGSR sensitivity done -> %s\n', outdir);
