%% =========================================================================
%  UKB_variability_sensitivity_parcellation.m   (SCRIPT - run cell by cell)
%
%  Parcellation sensitivity: Glasser 360 vs Schaefer 100 / 200 / 400.
%
%  A = main analysis : ukb_glasser_variability_2_0.mat        (360 parcels)
%  B = comparison    : ukb_Scheafer7n<N>p_variability_2_0.mat (N parcels)
%
%  Four parts, repeated for N = 100, 200 and 400:
%     1  mean similarity   both group-mean maps projected to fsaverage5
%                          (20,484 vertices, zeros -> NaN), Spearman + spin test
%     2  individual similarity  per-subject vertex-level Spearman rho + p
%     3  age effect        region-wise LMM on the Schaefer data, same covariates
%                          as the main analysis, Bonferroni -> mask
%     4  Pos / Neg         scores from the Glasser mask and from the Schaefer
%                          mask, 4 x 4 correlation matrix
%
%  ORDER: load -> rename eID -> table -> head-motion QC -> analysis.
%  Every Schaefer mat stores its eID as fMRI_Scheafer_eID_2_0 and the Glasser
%  mats as fMRI_Glasser_eID_2_0, so each is renamed immediately after loading.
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

fd_max    = 0.2;
n_vertex  = 20484;                   % fsaverage5, both hemispheres
n_glasser = 360;

load('/public/home/zhangjie/ZJLab/ZJLab_Toolset/rotate_parcellation-master/perm_centroid_info_fs5.mat', 'perm_id');
fprintf('perm_id: %s\n', mat2str(size(perm_id)));

covFormula = ['Sex_0_0+HeadMotion_2_0+Race_1+Race_2+Race_3+Race_4' ...
              '+SNR_2_0+Vol_WB_TIV_2_0+AgeAttend_2_0+(1|Centre_0_0)'];

%% ------------------------------------------------ 2. A: main analysis (Glasser)
% The Schaefer matrices are on the SAME pipeline as this Glasser matrix:
% vertex-level r(Schaefer200, gl_2_0) = +0.69, while r(Schaefer200, noGlobal)
% = -0.38. Using the noGlobal matrix here anti-correlates the two maps and
% leaves the Glasser age map with no Vpos regions at all, which is what made
% r_Vpos_vs_Glasser NaN.
S = load(fullfile(proj, 'ukb_glasser_variability_2_0.mat'));
Y_main   = double(S.var_glasser_2_0);
eid_main = S.fMRI_Glasser_eID_2_0;       % renamed on purpose
clear S
fprintf('Glasser 360: %d subjects\n', size(Y_main,1));

roi360 = arrayfun(@(k) sprintf('roi_%03d', k), 1:n_glasser, 'UniformOutput', false);
T_main = array2table(Y_main, 'VariableNames', roi360);
T_main.eid = double(eid_main);
T_main = movevars(T_main, 'eid', 'Before', 1);

%% --------------------------------- 3. covariates + head-motion QC (main data)
keep_vars = {'eid','AgeAttend_2_0','Sex_0_0','HeadMotion_2_0','SNR_2_0', ...
             'Vol_WB_TIV_2_0','Centre_0_0','Race_1','Race_2','Race_3','Race_4'};
keep_vars = keep_vars(ismember(keep_vars, CT.Properties.VariableNames));
CTk = CT(:, keep_vars);
CTk.eid = double(CTk.eid);

T_main = innerjoin(T_main, CTk, 'Keys', 'eid');
fprintf('after covariate merge: %d\n', height(T_main));
T_main = T_main(T_main.HeadMotion_2_0 <= fd_max, :);
fprintf('after FD <= %.2f mm: %d\n', fd_max, height(T_main));

%% ------------------------------ 4. projection operator + Glasser age map/mask
PG = zeros(n_vertex, n_glasser);
for k = 1:n_glasser
    u = zeros(1, n_glasser); u(k) = 1;
    PG(:,k) = parcel_to_surface(u, 'glasser_360_fsa5');
end
fprintf('Glasser projection operator: %s\n', mat2str(size(PG)));

Tm = T_main;  Tm.eid = [];
res_main = LMM_with_EffectSizes_Full(Tm, covFormula, {'AgeAttend_2_0'}, roi360);
res_main.p_bonf = min(res_main.p * n_glasser, 1);
res_main.mask = zeros(n_glasser, 1);
res_main.mask(res_main.p_bonf < 0.05 & res_main.t > 0) =  1;
res_main.mask(res_main.p_bonf < 0.05 & res_main.t < 0) = -1;
writetable(res_main, fullfile(outdir, 'sens_parc_age_effect_glasser.csv'));
fprintf('Glasser age map: %d Vpos / %d Vneg\n', ...
        sum(res_main.mask == 1), sum(res_main.mask == -1));

A = T_main{:, roi360};
eid_main = T_main.eid;

%% ============================================= 5. loop over the three atlases
summary_rows = table();

for N = [100 200 400]

    fprintf('\n========== Schaefer %d ==========\n', N);

    % ---- 5.1 load + rename eID -------------------------------------
    f = fullfile(proj, sprintf('ukb_Scheafer7n%dp_variability_2_0.mat', N));
    v = sprintf('var_Scheafer7n%dp_2_0', N);
    S = load(f, v, 'fMRI_Scheafer_eID_2_0');
    Y_N   = double(S.(v));
    eid_N = S.fMRI_Scheafer_eID_2_0;      % renamed on purpose
    clear S
    fprintf('Schaefer %d: %d subjects x %d parcels\n', N, size(Y_N,1), size(Y_N,2));

    % ---- 5.2 table + head-motion QC --------------------------------
    roiN = arrayfun(@(k) sprintf('s%d_%03d', N, k), 1:N, 'UniformOutput', false);
    T_N = array2table(Y_N, 'VariableNames', roiN);
    T_N.eid = double(eid_N);
    T_N = movevars(T_N, 'eid', 'Before', 1);
    T_N = innerjoin(T_N, CTk, 'Keys', 'eid');
    T_N = T_N(T_N.HeadMotion_2_0 <= fd_max, :);
    fprintf('after QC: %d subjects\n', height(T_N));

    [cm, ia, ib] = intersect(eid_main, T_N.eid);
    AA = A(ia, :);          % Glasser
    BB = T_N{ib, roiN};     % Schaefer
    fprintf('matched: %d subjects\n', numel(cm));

    % ---- 5.3 projection operator -----------------------------------
    PB = zeros(n_vertex, N);
    for k = 1:N
        u = zeros(1, N); u(k) = 1;
        PB(:,k) = parcel_to_surface(u, sprintf('schaefer_%d_fsa5', N));
    end

    % ================================================= PART 1  mean similarity
    xA = mean(AA, 1, 'omitnan')';
    xB = mean(BB, 1, 'omitnan')';
    sA = PG * xA;           % 20484 x 1
    sB = PB * xB;
    sA(sA == 0) = NaN;      % vertices outside the cortex
    sB(sB == 0) = NaN;

    r_mean = corr(sA, sB, 'Rows', 'pairwise', 'Type', 'spearman');
    p_spin = perm_sphere_p(sA, sB, perm_id(:, 1:min(5000, size(perm_id,2))), 'spearman');
    fprintf('mean similarity: rho = %.3f, spin p = %.4f\n', r_mean, p_spin);

    f1 = figure('Visible','off','Position',[100 100 520 480]);
    ok = isfinite(sA) & isfinite(sB);
    scatter(sA(ok), sB(ok), 3, [0.35 0.35 0.35], 'filled', 'MarkerFaceAlpha', 0.25); hold on
    pp = polyfit(sA(ok), sB(ok), 1);
    xx = linspace(min(sA(ok)), max(sA(ok)), 50);
    plot(xx, polyval(pp, xx), 'k-', 'LineWidth', 1);
    xlabel('variability, Glasser 360'); ylabel(sprintf('variability, Schaefer %d', N));
    title(sprintf('group-mean similarity (vertex level)\\nSpearman \\rho = %.3f, spin p = %.3f', ...
                  r_mean, p_spin));
    box off; axis square
    print(f1, fullfile(outdir, sprintf('sens_parc_%d_mean_similarity.pdf', N)), '-dpdf');
    print(f1, fullfile(outdir, sprintf('sens_parc_%d_mean_similarity.png', N)), '-dpng', '-r300');
    close(f1);

    % ============================================ PART 2  individual similarity
    % vertex-level Spearman for every subject, in chunks (20484 x 2000 doubles
    % per chunk is ~330 MB; the whole matrix at once would be 6 GB)
    okv = isfinite(sA);                 % vertices used by both atlases
    n   = numel(cm);
    rho = nan(n, 1);
    chunk = 2000;
    for st = 1:chunk:n
        ed = min(st + chunk - 1, n);
        VA = PG * AA(st:ed, :)';        % 20484 x k
        VB = PB * BB(st:ed, :)';
        VA = tiedrank(VA(okv, :));
        VB = tiedrank(VB(okv, :));
        VA = VA - mean(VA, 1);
        VB = VB - mean(VB, 1);
        rho(st:ed) = (sum(VA .* VB, 1) ./ ...
                      sqrt(sum(VA.^2, 1) .* sum(VB.^2, 1)))';
    end
    dfv = sum(okv) - 2;
    tstat  = rho .* sqrt(dfv ./ (1 - rho.^2));
    p_subj = 2 * tcdf(-abs(tstat), dfv);

    ok_sub = isfinite(rho) & isfinite(p_subj);
    fprintf('dropped %d subjects with a degenerate profile\n', sum(~ok_sub));
    rho = rho(ok_sub); p_subj = p_subj(ok_sub); cm_ok = cm(ok_sub);
    med_rho  = median(rho);
    frac_sig = mean(p_subj < 0.05);
    fprintf('vertex-level rho: median %.3f, IQR [%.3f, %.3f], n = %d\n', ...
            med_rho, quantile(rho,0.25), quantile(rho,0.75), numel(rho));
    fprintf('subjects with p < 0.05: %.1f%%\n', 100*frac_sig);

    f2 = figure('Visible','off','Position',[100 100 560 470]);
    histogram(rho, 60, 'FaceColor', [0.17 0.37 0.54], 'EdgeColor', 'none'); hold on
    if isfinite(med_rho), xline(med_rho, 'k-', 'LineWidth', 1); end
    xline(0, 'r:', 'LineWidth', 0.8);
    xlabel('vertex-level Spearman \rho within subject'); ylabel('subjects');
    title(sprintf('individual similarity (Schaefer %d)\\nmedian \\rho = %.3f, %.1f%% of subjects p < 0.05', ...
                  N, med_rho, 100*frac_sig));
    box off
    print(f2, fullfile(outdir, sprintf('sens_parc_%d_subject_similarity.pdf', N)), '-dpdf');
    print(f2, fullfile(outdir, sprintf('sens_parc_%d_subject_similarity.png', N)), '-dpng', '-r300');
    close(f2);

    writetable(table(cm_ok(:), rho, p_subj, 'VariableNames', {'eid','rho','p'}), ...
               fullfile(outdir, sprintf('sens_parc_%d_subject_similarity.csv', N)));

    % ==================================================== PART 3  age effect
    TN = T_N;  TN.eid = [];
    res_N = LMM_with_EffectSizes_Full(TN, covFormula, {'AgeAttend_2_0'}, roiN);
    res_N.p_bonf = min(res_N.p * N, 1);
    res_N.mask = zeros(N, 1);
    res_N.mask(res_N.p_bonf < 0.05 & res_N.t > 0) =  1;
    res_N.mask(res_N.p_bonf < 0.05 & res_N.t < 0) = -1;
    writetable(res_N, fullfile(outdir, sprintf('sens_parc_%d_age_effect.csv', N)));
    fprintf('Schaefer %d age map: %d Vpos / %d Vneg\n', ...
            N, sum(res_N.mask == 1), sum(res_N.mask == -1));

    % ==================================================== PART 4  Pos/Neg 4x4
    assert(any(res_main.mask == 1), 'Glasser mask has no Vpos regions');
    assert(any(res_main.mask == -1), 'Glasser mask has no Vneg regions');
    pos_main = mean(AA(:, res_main.mask ==  1), 2, 'omitnan');
    neg_main = mean(AA(:, res_main.mask == -1), 2, 'omitnan');
    pos_N    = mean(BB(:, res_N.mask ==  1), 2, 'omitnan');
    neg_N    = mean(BB(:, res_N.mask == -1), 2, 'omitnan');

    V = [pos_main, neg_main, pos_N, neg_N];
    labels = {'Vpos (G360)','Vneg (G360)', sprintf('Vpos (S%d)',N), sprintf('Vneg (S%d)',N)};
    vn = {'Vpos_G360','Vneg_G360', sprintf('Vpos_S%d',N), sprintf('Vneg_S%d',N)};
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
    title(sprintf('Pos / Neg correlation (Glasser vs Schaefer %d)', N));
    print(f4, fullfile(outdir, sprintf('sens_parc_%d_posneg_4x4.pdf', N)), '-dpdf');
    print(f4, fullfile(outdir, sprintf('sens_parc_%d_posneg_4x4.png', N)), '-dpng', '-r300');
    close(f4);

    writetable([table(string(labels'), 'VariableNames', {'score'}), ...
                array2table(R4, 'VariableNames', vn)], ...
               fullfile(outdir, sprintf('sens_parc_%d_posneg_4x4.csv', N)));

    % ---- 5.4 one summary row ----------------------------------------
    summary_rows = [summary_rows; table(N, numel(cm), r_mean, p_spin, ...
        med_rho, quantile(rho,0.025), quantile(rho,0.975), frac_sig, ...
        sum(res_N.mask == 1), sum(res_N.mask == -1), ...
        R4(1,3), R4(2,4), ...
        'VariableNames', {'parcellation','n_subject','r_mean_vertex','p_spin', ...
        'rho_median','rho_lo','rho_hi','frac_p_lt_05', ...
        'n_Vpos','n_Vneg','r_Vpos_vs_Glasser','r_Vneg_vs_Glasser'})]; %#ok<AGROW>
end

writetable(summary_rows, fullfile(outdir, 'sens_parc_summary.csv'));
disp(summary_rows);
fprintf('\nparcellation sensitivity done -> %s\n', outdir);
