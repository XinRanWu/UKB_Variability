%% =========================================================================
%  UKB_variability_sensitivity_spec.m   (SCRIPT - run cell by cell)
%
%  Three quick specification checks of the 360-region age map:
%     1  split-half reproducibility : random halves, age map in each,
%                                     correlation of the t-maps + Jaccard of
%                                     the Vpos / Vneg masks
%     2  socioeconomic covariates   : add education (EduAge_0_0) and Townsend
%                                     deprivation (TDI_0_0) to the model
%     3  quadratic age term         : linear effect adjusted for age^2, and the
%                                     age^2 term itself adjusted for age
%
%  All models use the same data and the same covariates as the main analysis:
%      Sex + Race_1..4 + HeadMotion + SNR + TIV + (1|Centre)
%  (age is the exposure, so it is NOT in covFormula)
%
%  OUTPUT results_pipeline/sensitivity/
%      sens_spec_summary.csv
%      sens_spec_figure.pdf/.png
%      sens_spec_<name>.csv   (full per-region results)
% =========================================================================

%% ------------------------------------------------------------------ 1. setup
proj = '/home1/zhangjie/ZJLab/UKBiobank_Project/project/Variability_Aging';
outdir = fullfile(proj, 'results_pipeline', 'sensitivity');
if ~exist(outdir, 'dir'); mkdir(outdir); end

addpath(genpath('/home1/zhangjie/DataAnalysis/wxr_toolbox/toolbox_matlab/WU_LabsTools'));

S = load(fullfile(proj, 'ukb_behaviour_variables.mat'), 'UKB_BrainXY');
T = S.UKB_BrainXY;
n_parcel = 360;
YList = arrayfun(@(k) sprintf('roi_%03d', k), 1:n_parcel, 'UniformOutput', false)';
YList = YList(ismember(YList, T.Properties.VariableNames));
fprintf('table: %d subjects x %d regions\n', height(T), numel(YList));

% IMPORTANT: LMM_with_EffectSizes_Full builds the formula as  y ~ x + covFormula.
% If covFormula ends with the random term, appending another covariate puts
% +(1|Centre_0_0) in the middle and every model fails silently (all NaN).
% So keep the fixed part and the random part separate and join them last.
covBase  = 'Sex_0_0+HeadMotion_2_0+Race_1+Race_2+Race_3+Race_4+SNR_2_0+Vol_WB_TIV_2_0';
covRnd   = '+(1|Centre_0_0)';
covFormula = [covBase covRnd];
rng(20241213);

%% --------------------------------------------------------- 2. reference map
res_main = LMM_with_EffectSizes_Full(T, covFormula, {'AgeAttend_2_0'}, YList);
res_main.p_bonf = min(res_main.p * n_parcel, 1);
res_main.mask = zeros(n_parcel,1);
res_main.mask(res_main.p_bonf < 0.05 & res_main.t > 0) =  1;
res_main.mask(res_main.p_bonf < 0.05 & res_main.t < 0) = -1;
fprintf('main map: %d Vpos / %d Vneg, t range [%.1f, %.1f]\n', ...
        sum(res_main.mask==1), sum(res_main.mask==-1), min(res_main.t), max(res_main.t));
writetable(res_main, fullfile(outdir, 'sens_spec_main.csv'));

%% ============================================ 3. CHECK 1  split-half
idx = randperm(height(T));
half = floor(height(T)/2);
T1 = T(idx(1:half), :);
T2 = T(idx(half+1:end), :);

res1 = LMM_with_EffectSizes_Full(T1, covFormula, {'AgeAttend_2_0'}, YList);
res2 = LMM_with_EffectSizes_Full(T2, covFormula, {'AgeAttend_2_0'}, YList);
res1.p_bonf = min(res1.p * n_parcel, 1);
res2.p_bonf = min(res2.p * n_parcel, 1);

r_split = corr(res1.t, res2.t, 'Rows', 'pairwise');
m1p = res1.p_bonf < 0.05 & res1.t > 0;  m2p = res2.p_bonf < 0.05 & res2.t > 0;
m1n = res1.p_bonf < 0.05 & res1.t < 0;  m2n = res2.p_bonf < 0.05 & res2.t < 0;
jac_pos = sum(m1p & m2p) / max(1, sum(m1p | m2p));
jac_neg = sum(m1n & m2n) / max(1, sum(m1n | m2n));
fprintf('split-half: r = %.3f | Vpos %d/%d, Jaccard %.2f | Vneg %d/%d, Jaccard %.2f\n', ...
        r_split, sum(m1p), sum(m2p), jac_pos, sum(m1n), sum(m2n), jac_neg);

%% ============================ 4. CHECK 2  add education and TDI
% EduAge_0_0 and TDI_0_0 are already columns of UKB_BrainXY (no join needed;
% joining them from UKB_BrainMRICov.txt silently kept only 18,852 subjects).
assert(all(ismember({'EduAge_0_0','TDI_0_0'}, T.Properties.VariableNames)), ...
       'EduAge_0_0 / TDI_0_0 missing from UKB_BrainXY');
fprintf('education: %d missing, TDI: %d missing\n', ...
        sum(isnan(T.EduAge_0_0)), sum(isnan(T.TDI_0_0)));

covFormula3 = [covBase '+EduAge_0_0+TDI_0_0' covRnd];
res_edu = LMM_with_EffectSizes_Full(T, covFormula3, {'AgeAttend_2_0'}, YList);
res_edu.p_bonf = min(res_edu.p * n_parcel, 1);
r_edu = corr(res_edu.t, res_main.t, 'Rows', 'pairwise');

m1 = res_main.mask == 1;  m2 = res_edu.p_bonf < 0.05 & res_edu.t > 0;
jac_edu_pos = sum(m1 & m2) / max(1, sum(m1 | m2));
m1 = res_main.mask == -1; m2 = res_edu.p_bonf < 0.05 & res_edu.t < 0;
jac_edu_neg = sum(m1 & m2) / max(1, sum(m1 | m2));
fprintf('+education/TDI: r(t-map) = %.3f, Jaccard Vpos %.2f / Vneg %.2f, median df = %d\n', ...
        r_edu, jac_edu_pos, jac_edu_neg, round(median(res_edu.DF)));
writetable(res_edu, fullfile(outdir, 'sens_spec_education_tdi.csv'));

%% ======================================== 5. CHECK 3  quadratic age term
% centre age before squaring: raw age and age^2 correlate at r ~ 0.999, which
% makes both coefficients unstable
T.Age_c  = T.AgeAttend_2_0 - mean(T.AgeAttend_2_0, 'omitnan');
T.Age_c2 = T.Age_c .^ 2;

% (a) linear effect, adjusted for curvature
covLin = [covBase '+Age_c2' covRnd];
res_lin = LMM_with_EffectSizes_Full(T, covLin, {'Age_c'}, YList);
res_lin.p_bonf = min(res_lin.p * n_parcel, 1);
r_lin = corr(res_lin.t, res_main.t, 'Rows', 'pairwise');

% (b) the curvature itself, adjusted for the linear term
covQuad = [covBase '+Age_c' covRnd];
res_quad = LMM_with_EffectSizes_Full(T, covQuad, {'Age_c2'}, YList);
res_quad.p_bonf = min(res_quad.p * n_parcel, 1);
sig_quad = res_quad.p_bonf < 0.05;
fprintf('quadratic: r(linear adjusted) = %.3f | age^2 significant in %d/%d regions (%.0f%% positive)\n', ...
        r_lin, sum(sig_quad), n_parcel, 100*mean(res_quad.t(sig_quad) > 0));
writetable(res_lin,  fullfile(outdir, 'sens_spec_age_linear_adjusted.csv'));
writetable(res_quad, fullfile(outdir, 'sens_spec_age_quadratic.csv'));

%% ------------------------------------------------------------- 6. figure
f = figure('Visible','off','Position',[100 100 1150 380]);

subplot(1,3,1)
scatter(res1.t, res2.t, 24, [0.35 0.35 0.35], 'filled', 'MarkerFaceAlpha', 0.5); hold on
plot([-30 30], [-30 30], 'k-', 'LineWidth', 0.8);
xlabel('t, first half'); ylabel('t, second half');
title(sprintf('split-half: r = %.3f', r_split)); box off; axis square

subplot(1,3,2)
scatter(res_main.t, res_edu.t, 24, [0.17 0.37 0.54], 'filled', 'MarkerFaceAlpha', 0.5); hold on
plot([-30 30], [-30 30], 'k-', 'LineWidth', 0.8);
xlabel('t, main model'); ylabel('t, + education / TDI');
title(sprintf('socioeconomic covariates: r = %.3f', r_edu)); box off; axis square

subplot(1,3,3)
histogram(res_quad.t, 40, 'FaceColor', [0.62 0.76 0.86], 'EdgeColor', 'none'); hold on
xline(0, 'k-', 'LineWidth', 0.8);
xlabel('t of age^2 term'); ylabel('regions');
title(sprintf('age^2: %d / %d regions significant', sum(sig_quad), n_parcel)); box off

sgtitle('specification checks of the 360-region age map', 'FontWeight', 'bold');
try
    print(f, fullfile(outdir, 'sens_spec_figure.pdf'), '-dpdf');
    print(f, fullfile(outdir, 'sens_spec_figure.png'), '-dpng', '-r300');
catch
    saveas(f, fullfile(outdir, 'sens_spec_figure.png'));
end
close(f);

%% ----------------------------------------------------------- 7. summary
S_out = table( ...
    {'split_half'; 'education_TDI'; 'age_linear_adjusted'; 'age_quadratic'}, ...
    [r_split; r_edu; r_lin; NaN], ...
    [jac_pos; jac_edu_pos; NaN; NaN], ...
    [jac_neg; jac_edu_neg; NaN; NaN], ...
    [NaN; NaN; NaN; sum(sig_quad)], ...
    'VariableNames', {'check','r_with_main_tmap','jaccard_Vpos','jaccard_Vneg','n_sig_quadratic'});
writetable(S_out, fullfile(outdir, 'sens_spec_summary.csv'));
disp(S_out);
fprintf('\nspecification checks done -> %s\n', outdir);
