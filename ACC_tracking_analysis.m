clear all
clc
close all

%% ==========================================================
% ACC PARTICLE TRACKING & DIFFUSIOPHORESIS ANALYSIS
% v2 - Optimised & corrected
% Sophie Roman - 2026
%
% Pipeline overview:
%   1. Load a TIFF image sequence
%   2. Detect calcite grains in every frame
%   3. Detect moving ACC (amorphous calcium carbonate) particles via
%      frame differencing
%   4. Track ACC particles across frames (nearest-neighbour linking)
%   5. Filter tracks on physically plausible speed / consistency
%   6. Compute velocities, MSD, directionality statistics and various
%      diagnostic plots relative to distance from the calcite grains
% ==========================================================

%% ----------------------------------------------------------
% PARAMETERS
%% ----------------------------------------------------------
dt          = 2;         % time between frames (s)
px2m        = 0.18e-6;   % pixel size (m/px)
MaxDisp     = 70;        % max displacement for tracking (pixels) between 2 frames
v_max_phys  = 10;        % max phoretic velocity (µm/s)
cv_max      = 3;         % max coefficient of variation of step speed within a track
minGrain    = 1000;      % min grain area (px^2)
maxGrain    = 60000;     % max grain area (px^2)
maxLostFrames = 2;       % frames a track can be "lost" before deletion
minTrackLen = 3;         % minimum track length to be analysed
nFrames_max = 100;       % max number of frames to process (Inf = all)

% Grain detection parameters
level_offset  = 1.12;
solidity_par  = 0.3;
circular_par  = 0.2;

% Brownian reference (R = 1 µm sphere in water at 20°C)
kB = 1.38e-23;  T_K = 293.15;  eta = 1e-3;  R_particle = 1e-6;
D_brownian = kB * T_K / (6*pi*eta*R_particle);
brownian_velocity = sqrt(2*D_brownian*dt) / dt; % m/s

% ACC detection parameters
minACC_px       = 10;   % min ACC blob size (px^2) - tune as needed
maxACC_px       = 400;  % max ACC blob size (px^2) - tune as needed
grain_margin_px = 5;    % safety margin around grains (px) - tune as needed
% e.g. 15 px ~= 2.7 µm with px2m = 0.18 µm/px

% ACC overlay export (grayscale frame + ACC highlighted in red)
acc_overlay_mode     = 'contour';   % 'contour' or 'filled'
acc_overlay_color    = [255 0 0];   % RGB colour used to highlight ACC
acc_overlay_thick_px = 1;           % contour thickness (px), only used if mode = 'contour'

fprintf('=== ACC Tracking Analysis ===\n')
fprintf('Brownian reference velocity: %.3f um/s\n', brownian_velocity*1e6)

%% ----------------------------------------------------------
% LOAD IMAGE SEQUENCE
%% ----------------------------------------------------------
[fname, path] = uigetfile('*.tif', 'Select first image');
cd(path)
files   = dir('*.tif');
nFrames = length(files);

% Cap the number of frames actually processed
nFrames = min(nFrames, nFrames_max);
files   = files(1:nFrames);

mkdir PostProcessingData

%% ----------------------------------------------------------
% SAVE PARAMETERS TO TEXT FILE
%% ----------------------------------------------------------
param_file = fullfile('PostProcessingData', 'parameters.txt');
fid = fopen(param_file, 'w');

fprintf(fid, '=== Analysis Parameters ===\n');
fprintf(fid, 'Date: %s\n', datestr(now, 'yyyy-mm-dd HH:MM:SS'));
fprintf(fid, 'Folder: %s\n\n', path);

fprintf(fid, '--- Acquisition ---\n');
fprintf(fid, 'dt                = %g s\n',    dt);
fprintf(fid, 'px2m              = %g m/px  (%.4f um/px)\n', px2m, px2m*1e6);

fprintf(fid, '\n--- Tracking ---\n');
fprintf(fid, 'MaxDisp           = %d px  (%.2f um/frame at v_max)\n', MaxDisp, MaxDisp*px2m*1e6);
fprintf(fid, 'maxLostFrames     = %d frames\n', maxLostFrames);
fprintf(fid, 'minTrackLen       = %d frames\n', minTrackLen);

fprintf(fid, 'nFrames_max     = %d (processed %d / %d available)\n', ...
    nFrames_max, nFrames, length(dir('*.tif')));

fprintf(fid, '\n--- ACC detection ---\n');
fprintf(fid, 'minACC_px       = %d px^2  (%.3f um^2)\n', minACC_px, minACC_px*(px2m*1e6)^2);
fprintf(fid, 'maxACC_px       = %d px^2  (%.3f um^2)\n', maxACC_px, maxACC_px*(px2m*1e6)^2);
fprintf(fid, 'grain_margin_px = %d px   (%.2f um)\n',  grain_margin_px, grain_margin_px*px2m*1e6);
fprintf(fid, 'ACC threshold   = mean + 4*std of D_f\n');
fprintf(fid, 'acc_overlay_mode     = %s\n', acc_overlay_mode);
fprintf(fid, 'acc_overlay_color    = [%d %d %d]\n', acc_overlay_color(1), acc_overlay_color(2), acc_overlay_color(3));
fprintf(fid, 'acc_overlay_thick_px = %d px\n', acc_overlay_thick_px);

fprintf(fid, '\n--- Post-filtering ---\n');
fprintf(fid, 'v_max_phys        = %g um/s\n',  v_max_phys);
fprintf(fid, 'max_step_px       = %.1f px/frame\n', v_max_phys*1e-6*dt/px2m);
fprintf(fid, 'cv_max            = %g\n',         cv_max);

fprintf(fid, '\n--- Grain detection ---\n');
fprintf(fid, 'minGrain          = %d px^2  (%.2f um^2)\n', minGrain, minGrain*(px2m*1e6)^2);
fprintf(fid, 'maxGrain          = %d px^2  (%.2f um^2)\n', maxGrain, maxGrain*(px2m*1e6)^2);
fprintf(fid, 'level_offset      = %g\n',  level_offset);
fprintf(fid, 'solidity_par      = %g\n',  solidity_par);
fprintf(fid, 'circular_par      = %g\n',  circular_par);

fprintf(fid, '\n--- Brownian reference ---\n');
fprintf(fid, 'R_particle        = %g um\n',   R_particle*1e6);
fprintf(fid, 'T                 = %g K\n',    T_K);
fprintf(fid, 'eta               = %g Pa.s\n', eta);
fprintf(fid, 'D_brownian        = %.3e m^2/s\n', D_brownian);
fprintf(fid, 'brownian_velocity = %.4f um/s\n', brownian_velocity*1e6);

fclose(fid);
fprintf('Parameters saved to %s\n', param_file)

fprintf('Loading %d images (out of %d available)...\n', nFrames, length(dir('*.tif')))
for i = 1:nFrames
    tmp = imread(files(i).name);
    if i == 1
        I = zeros(size(tmp,1), size(tmp,2), nFrames);
    end
    I(:,:,i) = double(tmp);
end
[Ny, Nx, ~] = size(I);
I0 = I(:,:,1);
fprintf('Done: %d x %d px, %d frames\n', Ny, Nx, nFrames)

%% ----------------------------------------------------------
% DETECT CALCITE GRAINS (all frames)
%% ----------------------------------------------------------
fprintf('Detecting calcite grains...\n')

grainMask  = false(Ny, Nx, nFrames);
grainProps = cell(nFrames, 1);

for t = 1:nFrames
    img    = mat2gray(I(:,:,t));
    imgInv = imcomplement(img);
    level  = graythresh(imgInv);
    bw     = imgInv > level * level_offset;
    bw     = imfill(bw, 'holes');
    bw     = bwareaopen(bw, minGrain);
    cc     = bwconncomp(bw);
    stats  = regionprops(cc, 'Area', 'Perimeter', 'Solidity');

    area     = [stats.Area];
    solidity = [stats.Solidity];
    circ     = 4*pi*[stats.Area] ./ [stats.Perimeter].^2;
    idx      = area > minGrain & area < maxGrain & solidity > solidity_par & circ > circular_par;
    BW_final = ismember(labelmatrix(cc), find(idx));

    grainMask(:,:,t) = BW_final;
    grainProps{t}    = regionprops(BW_final, 'Area', 'Centroid', 'EquivDiameter');
end

%% ----------------------------------------------------------
% DISTANCE MAP (recomputed every frame, stored as a 3-D array)
% NOTE: an earlier version only used frame 1 for this - here we store
% one distance map per frame so that grain growth/movement is accounted
% for correctly.
%% ----------------------------------------------------------
fprintf('Computing per-frame distance maps...\n')
distMap = zeros(Ny, Nx, nFrames);
for t = 1:nFrames
    distMap(:,:,t) = bwdist(grainMask(:,:,t));
end

% Display first-frame map for reference
figure
imagesc(distMap(:,:,1) * px2m * 1e6); axis image; colorbar
title('Distance to calcite - frame 1 (um)')
saveas(gcf,'PostProcessingData/Distance_map.png')
savefig( 'PostProcessingData/Distance_map.fig')

%% ----------------------------------------------------------
% DETECT MOVING ACC (frame differencing)
%% ----------------------------------------------------------
fprintf('Detecting moving ACC...\n')

reference  = 50000;
ACC        = cell(nFrames-1, 1);
ACCmask    = false(Ny, Nx, nFrames-1);

for t = 1:nFrames-1
    I1c = double(imcomplement(uint16(I(:,:,t))));
    I2c = double(imcomplement(uint16(I(:,:,t+1))));
    img1_norm = I1c / mean(I1c(:)) * reference;
    img2_norm = I2c / mean(I2c(:)) * reference;

    D   = abs(img2_norm - img1_norm);
    D_f = imgaussfilt(D, 1.5);

    % Threshold on the differenced/filtered image
    thr = mean(D_f(:)) + 4 * std(D_f(:));
    bw  = D_f > thr;

    % Size filter
    bw = bwareaopen(bw, minACC_px);
    cc = bwconncomp(bw);
    stats_acc = regionprops(cc, 'Area');
    idx_acc = find([stats_acc.Area] <= maxACC_px);
    bw = ismember(labelmatrix(cc), idx_acc);

    % Exclude grain areas (+ safety margin): use the union of grain
    % masks from frame t and t+1 to be safe
    grain_dilated = imdilate(grainMask(:,:,t) | grainMask(:,:,t+1), ...
        strel('disk', grain_margin_px));
    bw = bw & ~grain_dilated;

    ACCmask(:,:,t) = bw;
    ACC{t} = regionprops(bw, 'Centroid', 'Area');
end

%% ----------------------------------------------------------
% SAVE ACC OVERLAY TIFF SEQUENCE
% Grayscale source frame with detected ACC particles highlighted in red,
% either as a filled region or as an outline (acc_overlay_mode).
%% ----------------------------------------------------------
fprintf('Saving ACC overlay images (%s mode)...\n', acc_overlay_mode)

acc_folder = fullfile('PostProcessingData', 'ACC_overlay');
mkdir(acc_folder);

for t = 1:nFrames-1
    % Reuse the original image name (without extension)
    [~, base_name, ~] = fileparts(files(t).name);

    % 8-bit grayscale version of the source frame, replicated to RGB
    gray_u8  = im2uint8(mat2gray(I(:,:,t)));
    overlay_rgb = repmat(gray_u8, [1 1 3]);

    % Build the highlight mask: either the filled ACC blobs, or just
    % their outline (optionally thickened by acc_overlay_thick_px)
    acc_bw = ACCmask(:,:,t);
    if strcmpi(acc_overlay_mode, 'filled')
        highlight = acc_bw;
    else
        highlight = bwperim(acc_bw);
        if acc_overlay_thick_px > 1
            highlight = imdilate(highlight, strel('disk', acc_overlay_thick_px - 1));
        end
    end

    % Paint the highlighted pixels in the chosen colour on each channel
    for c = 1:3
        channel = overlay_rgb(:,:,c);
        channel(highlight) = acc_overlay_color(c);
        overlay_rgb(:,:,c) = channel;
    end

    out_name = fullfile(acc_folder, [base_name '_ACC_overlay.tif']);
    imwrite(overlay_rgb, out_name);
end

fprintf('  -> %d overlay images saved in: %s\n', nFrames-1, acc_folder)

%% ----------------------------------------------------------
% TRACK ACC PARTICLES (nearest-neighbour linking, no acceleration filter)
%% ----------------------------------------------------------
fprintf('Tracking ACC particles...\n')

tracks = struct('id',{}, 'data',{}, 'lastFrame',{}, 'active',{});
nextID = 0;

for t = 1:length(ACC)
    if isempty(ACC{t}); continue; end
    pts  = cat(1, ACC{t}.Centroid);
    used = false(size(pts,1), 1);

    % Assign detections to existing tracks (nearest neighbour only)
    for k = 1:length(tracks)
        if tracks(k).lastFrame < t - maxLostFrames; continue; end
        lastPos = tracks(k).data(end, 2:3);
        D_mat   = sqrt(sum((pts - lastPos).^2, 2));
        [sorted_d, sorted_i] = sort(D_mat);
        for ci = 1:length(sorted_d)
            if sorted_d(ci) >= MaxDisp || used(sorted_i(ci)); continue; end
            tracks(k).data      = [tracks(k).data; t pts(sorted_i(ci),:)];
            tracks(k).lastFrame = t;
            tracks(k).active    = true;
            used(sorted_i(ci))  = true;
            break
        end
    end

    % Start new tracks for unassigned detections
    for i = 1:size(pts,1)
        if ~used(i)
            nextID = nextID + 1;
            tracks(nextID).id        = nextID;
            tracks(nextID).data      = [t pts(i,:)];
            tracks(nextID).lastFrame = t;
            tracks(nextID).active    = true;
        end
    end

    % Mark tracks not updated this frame as inactive
    for k = 1:length(tracks)
        if tracks(k).lastFrame ~= t
            tracks(k).active = false;
        end
    end
end

fprintf('Raw tracks: %d\n', length(tracks))

%% ----------------------------------------------------------
% POST-FILTERING ON PHYSICAL CRITERIA
%% ----------------------------------------------------------
v_max_phy   = 10e-6;                   % max physical velocity (m/s)
max_step_px = v_max_phy * dt / px2m;   % max displacement per frame (pixels)
cv_max      = 3;                       % max coefficient of variation

tracks_clean    = [];
n_rejected_len  = 0;
n_rejected_vmax = 0;
n_rejected_cv   = 0;

for k = 1:length(tracks)
    tr = tracks(k).data;

    % Criterion 1: minimum length
    if size(tr,1) < minTrackLen
        n_rejected_len = n_rejected_len + 1;
        continue
    end

    % Criterion 2: max per-step speed (physical filter)
    dx = diff(tr(:,2));   % pixels
    dy = diff(tr(:,3));
    step_sizes = sqrt(dx.^2 + dy.^2);   % pixels/frame
    if max(step_sizes) > max_step_px
        n_rejected_vmax = n_rejected_vmax + 1;
        continue
    end

    % Criterion 3: coefficient of variation of step speed
    % (removes erratic tracks likely caused by mis-linking)
    v_steps = step_sizes * px2m / dt;   % m/s
    if mean(v_steps) > 0
        cv = std(v_steps) / mean(v_steps);
        if cv > cv_max
            n_rejected_cv = n_rejected_cv + 1;
            continue
        end
    end

    tracks_clean = [tracks_clean, tracks(k)];
end

fprintf('Tracks kept: %d / %d\n', length(tracks_clean), length(tracks))
fprintf('  Rejected (too short)          : %d\n', n_rejected_len)
fprintf('  Rejected (speed > %.0f um/s)   : %d\n', v_max_phy*1e6, n_rejected_vmax)
fprintf('  Rejected (CV > %.1f)           : %d\n', cv_max, n_rejected_cv)

% Use tracks_clean for everything downstream
tracks = tracks_clean;

%% Precompute grain pixel positions per frame
fprintf('Precalculating grain positions...\n')
grainPixels = cell(nFrames, 1);
for t = 1:nFrames
    [gy, gx] = find(grainMask(:,:,t));
    grainPixels{t} = [gx, gy];   % store as an N-by-2 matrix
end

%% ----------------------------------------------------------
% VELOCITY & DISPLACEMENT (per-step AND per-track summary)
% NOTE: uses the per-frame distMap for each detection point
%% ----------------------------------------------------------
fprintf('Computing velocities...\n')

velocity        = [];
dist_to_calcite = [];
xpos            = [];
ypos            = [];

% Per-step data, used later for MSD and vector plots
allSteps = struct('x',{}, 'y',{}, 'vx',{}, 'vy',{}, 'speed',{}, 'frame',{}, 'dist',{});
stepIdx = 0;

for k = 1:length(tracks)
    tr = tracks(k).data;
    if size(tr,1) < minTrackLen
        continue
    end

    dx_px = diff(tr(:,2));   % pixels
    dy_px = diff(tr(:,3));
    dx_m  = dx_px * px2m;
    dy_m  = dy_px * px2m;
    v     = sqrt(dx_m.^2 + dy_m.^2) / dt;   % speed, m/s per step
    avg_v = median(v);

    x0 = round(tr(1,2));
    y0 = round(tr(1,3));
    if x0 < 1 || x0 > Nx || y0 < 1 || y0 > Ny; continue; end

    % Use the distance map from the track's first frame, not always frame 1
    t0 = tr(1,1);
    t0 = max(1, min(t0, nFrames));
    d0 = distMap(y0, x0, t0) * px2m;   % m

    velocity        = [velocity;        avg_v];
    xpos            = [xpos;            x0];
    ypos            = [ypos;            y0];
    dist_to_calcite = [dist_to_calcite; d0];

    % Per-step storage for vector display and MSD
    for s = 1:length(dx_px)
        stepIdx = stepIdx + 1;
        allSteps(stepIdx).x     = tr(s,2);
        allSteps(stepIdx).y     = tr(s,3);
        allSteps(stepIdx).vx    = dx_m(s) / dt;  % m/s
        allSteps(stepIdx).vy    = dy_m(s) / dt;
        allSteps(stepIdx).speed = v(s);
        allSteps(stepIdx).frame = tr(s,1);
        ts = max(1, min(tr(s,1), nFrames));
        xs = max(1, min(round(tr(s,2)), Nx));
        ys = max(1, min(round(tr(s,3)), Ny));
        allSteps(stepIdx).dist  = distMap(ys, xs, ts) * px2m;
    end
end

%% ----------------------------------------------------------
% MSD ANALYSIS
% Computes MSD(tau) averaged over all sufficiently long tracks
%% ----------------------------------------------------------
fprintf('Computing MSD...\n')

maxLag    = 20;   % max lag, in frames
msd_sum   = zeros(maxLag, 1);
msd_count = zeros(maxLag, 1);

for k = 1:length(tracks)
    tr = tracks(k).data;
    n  = size(tr,1);
    if n < minTrackLen + 1; continue; end

    xy = tr(:,2:3) * px2m;   % convert to metres

    for lag = 1:min(maxLag, n-1)
        dr2 = sum((xy(lag+1:end,:) - xy(1:end-lag,:)).^2, 2);  % squared displacements
        msd_sum(lag)   = msd_sum(lag)   + sum(dr2);
        msd_count(lag) = msd_count(lag) + length(dr2);
    end
end

valid_lags = msd_count > 0;
tau        = (1:maxLag)' * dt;                               % seconds
MSD        = msd_sum(valid_lags) ./ msd_count(valid_lags);   % m^2

% Fit a power law MSD ~ t^alpha in log-log space to get the anomalous
% diffusion exponent alpha (only fit the first 25% of lags, where the
% statistics are most reliable)
log_tau = log(tau(valid_lags));
log_MSD = log(MSD);

max_lag_fit = max(1, round(maxLag / 4));
log_tau_fit = log_tau(1:max_lag_fit);
log_MSD_fit = log_MSD(1:max_lag_fit);
p_msd = polyfit(log_tau_fit, log_MSD_fit, 1);
alpha = p_msd(1);

fprintf('MSD anomalous exponent alpha = %.3f (1 = Brownian, >1 = superdiffusive)\n', alpha)

figure
loglog(tau(valid_lags)*1e0, MSD*1e12, 'bo-', 'LineWidth', 1.5)
hold on
% Reference Brownian line
msd_brownian = 2 * D_brownian .* tau(valid_lags);
loglog(tau(valid_lags), msd_brownian*1e12, 'r--', 'LineWidth', 1.5)
xlabel('Lag time tau (s)')
ylabel('MSD (um^2)')
legend(sprintf('Data (alpha = %.2f)', alpha), 'Brownian (alpha = 1)')
title('Mean Square Displacement')
grid on
saveas(gcf,'PostProcessingData/MSD.png')
savefig( 'PostProcessingData/MSD.fig')

% MSD together with the number of contributing pairs per lag
figure
yyaxis left
loglog(tau(valid_lags), MSD*1e12, 'bo-', 'LineWidth', 1.5)
ylabel('MSD (um^2)')
yyaxis right
semilogy(tau(valid_lags), msd_count(valid_lags), 'r--')
ylabel('Number of pairs contributing to MSD')
xlabel('Lag time tau (s)')
title('MSD and associated statistics')
saveas(gcf,'PostProcessingData/MSD_stat.png')
savefig( 'PostProcessingData/MSD_stat.fig')

%% ----------------------------------------------------------
% DIRECTIONALITY
% Statistical test: mean(cos theta) over the half-circle [0, 180 deg]
% theta = angle between the particle velocity vector and the
%         particle -> nearest grain vector
%   theta = 0    -> particle moves toward the grain
%   theta = 180  -> particle moves away from the grain
%   theta = 90   -> motion perpendicular to the radial direction (isotropic)
%
% Statistic used: mean(cos(theta))
%   mean_cos > 0  -> bias toward the grain
%   mean_cos ~ 0  -> isotropic motion (H0)
%   mean_cos < 0  -> bias away from the grain
%
% Under H0 (uniform distribution on [0, pi]):
%   E[cos(theta)]   = 0
%   std[cos(theta)] = 1/sqrt(2)
%   -> z-test: z = mean_cos / (std_H0 / sqrt(n))
%% ----------------------------------------------------------

fprintf('Computing directionality...\n')

% Preallocation
maxSteps   = sum(arrayfun(@(x) max(0, size(x.data,1)-1), tracks));
angleList  = zeros(maxSteps, 1);
radialList = zeros(maxSteps, 1);
speedList  = zeros(maxSteps, 1);   % step speed (um/s)
n_steps    = 0;

for k = 1:length(tracks)
    tr = tracks(k).data;
    if size(tr,1) < minTrackLen; continue; end

    for s = 1:size(tr,1)-1

        x_s = max(1, min(round(tr(s,2)), Nx));
        y_s = max(1, min(round(tr(s,3)), Ny));
        t_s = max(1, min(round(tr(s,1)), nFrames));

        vx = tr(s+1,2) - tr(s,2);   % pixels
        vy = tr(s+1,3) - tr(s,3);
        if norm([vx vy]) == 0; continue; end

        gxy = grainPixels{t_s};
        if isempty(gxy); continue; end

        gx = gxy(:,1);
        gy = gxy(:,2);
        d2       = (gx - x_s).^2 + (gy - y_s).^2;
        [~, ind] = min(d2);

        rx     = gx(ind) - x_s;
        ry     = gy(ind) - y_s;
        r_norm = norm([rx ry]);
        if r_norm == 0; continue; end

        v_norm    = norm([vx vy]);
        cos_theta = (vx*rx + vy*ry) / (v_norm * r_norm);
        cos_theta = max(min(cos_theta, 1), -1);

        n_steps = n_steps + 1;
        angleList(n_steps)  = acosd(cos_theta);
        radialList(n_steps) = (vx*rx + vy*ry) / r_norm;
        speedList(n_steps)  = v_norm * px2m / dt * 1e6;   % um/s
    end
end

angleList  = angleList(1:n_steps);
radialList = radialList(1:n_steps);
speedList  = speedList(1:n_steps);

fprintf('Total steps analysed: %d\n', n_steps)

%% ----------------------------------------------------------
% DIRECTIONALITY TESTS PER SPEED RANGE
%% ----------------------------------------------------------
v_split = 2.0;   % um/s - threshold separating the two speed regimes
                 % (consistent with the threshold already used for the
                 % quiver plots: red > 2 um/s). Adjust if the bimodal
                 % speed distribution has a different valley for this
                 % dataset (see the "Brownian.png" figure).

idx_slow_dir = speedList <= brownian_velocity*1e6;   % mode 1: near-Brownian
idx_fast_dir = speedList >  v_split;                 % mode 2: fast

stats_all  = directionalityTest(angleList,               'All',              'PostProcessingData');
stats_slow = directionalityTest(angleList(idx_slow_dir), 'Slow_leqBrownian',  'PostProcessingData');
stats_fast = directionalityTest(angleList(idx_fast_dir), 'Fast_gt2umps',      'PostProcessingData');

% Save a summary text file (columns include both the net-bias test and
% the axial-alignment test)
fid = fopen('PostProcessingData/Directionality_summary.txt','w');
fprintf(fid, 'label\tn\tmean_cos\tz\tp\tmean_cos2\tz2\tp2\n');
for st = [stats_all, stats_slow, stats_fast]
    fprintf(fid, '%s\t%d\t%.4f\t%.3f\t%.3e\t%.4f\t%.3f\t%.3e\n', ...
        st.label, st.n, st.mean_cos, st.z, st.p, st.mean_cos2, st.z2, st.p2);
end
fclose(fid);

mean_cos = stats_all.mean_cos;  % kept for compatibility with the rest of the script
p_val    = stats_all.p;
n_steps  = stats_all.n;
sgtitle(sprintf('Directionality - %d steps analysed', n_steps), 'FontSize', 11)

% Save
saveas(gcf, 'PostProcessingData/Directionality_polar.png')
savefig(    'PostProcessingData/Directionality_polar.fig')
saveas(gcf, 'PostProcessingData/Directionality_linear.png')
savefig(    'PostProcessingData/Directionality_linear.fig')

fprintf('Directionality figures saved.\n')

% Radial velocity vs distance
radialDist = zeros(stepIdx,1);
radialV    = zeros(stepIdx,1);

for si = 1:stepIdx
    x_s = max(1,min(round(allSteps(si).x), Nx));
    y_s = max(1,min(round(allSteps(si).y), Ny));
    t_s = max(1,min(allSteps(si).frame, nFrames));
    gxy = grainPixels{t_s};
    if isempty(gxy); continue; end
    gx = gxy(:,1);  gy = gxy(:,2);
    if isempty(gx); continue; end

    d2 = (gx-x_s).^2 + (gy-y_s).^2;
    [~,ind] = min(d2);
    rx = gx(ind)-x_s;  ry = gy(ind)-y_s;
    r_n = norm([rx ry]);
    if r_n == 0; continue; end

    vx_si = allSteps(si).vx;  vy_si = allSteps(si).vy;
    % Divide by r_n (pixels) only, to normalise the direction vector.
    % vx_si, vy_si are in m/s; rx, ry are in pixels -> result in m/s
    radialV(si)    = (vx_si*rx + vy_si*ry) / r_n;   % m/s
    radialDist(si) = allSteps(si).dist;             % m
end

figure
scatter(radialDist*1e6, radialV*1e6, 5, 'filled', 'MarkerFaceAlpha', 0.3)
hold on
yline(0, 'k--', 'LineWidth', 1.5)
yline( brownian_velocity*1e6, 'r--', 'LineWidth', 1, 'Label', '+Brownian')
yline(-brownian_velocity*1e6, 'r--', 'LineWidth', 1, 'Label', '-Brownian')
xlabel('Distance from grain (um)')
ylabel('Radial velocity (um/s)  [+ = toward grain]')
title('Radial velocity component vs distance')
saveas(gcf,'PostProcessingData/Radial_velocity_vs_distance.png')
savefig( 'PostProcessingData/Radial_velocity_vs_distance.fig')

%% ----------------------------------------------------------
% MEAN RADIAL VELOCITY vs DISTANCE (binned, one curve per grain)
%% ----------------------------------------------------------
fprintf('Computing mean radial velocity vs distance per grain...\n')

firstFrameGrains_rad = grainProps{1};
if isempty(firstFrameGrains_rad)
    warning('No grains detected in frame 1 - skipping radial velocity-vs-distance plot')
else
    grain_positions_rad = cat(1, firstFrameGrains_rad.Centroid);
    bin_edges_rad   = 0:10:100;
    bin_centers_rad = bin_edges_rad(1:end-1) + 5;
    nBins_rad   = length(bin_centers_rad);
    nGrains_rad = size(grain_positions_rad,1);

    % radialDist/radialV are 0 for steps where no grain was found
    % (empty grainPixels) - exclude those
    validRadial = radialDist > 0;

    % Position (in um) of each step, in the same order as radialDist/radialV
    xstep_um = ([allSteps.x] * px2m * 1e6).';
    ystep_um = ([allSteps.y] * px2m * 1e6).';

    radialDist_um = radialDist * 1e6;   % um
    radialV_ums   = radialV    * 1e6;   % um/s, + = toward the grain

    all_mean_vr = NaN(nBins_rad, nGrains_rad);
    all_std_vr  = NaN(nBins_rad, nGrains_rad);

    for gi = 1:nGrains_rad
        gx_i = grain_positions_rad(gi,1) * px2m * 1e6;
        gy_i = grain_positions_rad(gi,2) * px2m * 1e6;
        d2g  = sqrt((xstep_um - gx_i).^2 + (ystep_um - gy_i).^2);

        for bi = 1:nBins_rad
            in_bin = validRadial & d2g >= bin_edges_rad(bi) & d2g < bin_edges_rad(bi+1);
            if sum(in_bin) > 0
                all_mean_vr(bi, gi) = mean(radialV_ums(in_bin));
                all_std_vr( bi, gi) = std( radialV_ums(in_bin));
            end
        end
    end

    figure; hold on
    colors_rad = jet(nGrains_rad);
    for gi = 1:nGrains_rad
        valid = ~isnan(all_mean_vr(:,gi));
        if sum(valid) > 0
            errorbar(bin_centers_rad(valid), all_mean_vr(valid,gi), all_std_vr(valid,gi), ...
                'o-', 'Color', colors_rad(gi,:), 'LineWidth',1.5, ...
                'DisplayName', sprintf('Grain %d', gi))
        end
    end
    yline(0, 'k-', 'LineWidth', 1)
    yline( brownian_velocity*1e6, 'r--', 'Brownian', 'LineWidth',1.5)
    yline(-brownian_velocity*1e6, 'r--', 'LineWidth',1.5)
    xlabel('Distance from grain (um)')
    ylabel('Mean radial velocity (um/s)  [+ = toward grain]')
    title('Mean ACC radial velocity vs. distance for all grains')
    legend('Location','bestoutside')
    grid on
    saveas(gcf,'PostProcessingData/MeanRadialVelocity_vs_Distance_AllGrains.png')
    savefig( 'PostProcessingData/MeanRadialVelocity_vs_Distance_AllGrains.fig')
end

%% ----------------------------------------------------------
% VELOCITY MAP (colour-coded by speed)
%% ----------------------------------------------------------
I0_rgb = repmat(double(I0)/65535, [1,1,3]);

figure
imshow(I0_rgb); hold on
validIdx = velocity*1e6 > 0 & velocity*1e6 <= 5;
scatter(xpos(validIdx), ypos(validIdx), 25, velocity(validIdx)*1e6, 'filled')
colormap(jet); colorbar; caxis([0 5])
title('Velocity map on 16-bit original image (0-5 um/s)')
saveas(gcf,'PostProcessingData/Color_mapVelocity.png')
savefig( 'PostProcessingData/Color_mapVelocity.fig')

%% ----------------------------------------------------------
% RADIAL VELOCITY MAP (colour-coded by signed radial velocity)
%% ----------------------------------------------------------
fprintf('Plotting radial velocity map...\n')

x_rad_step = [allSteps.x].';   % pixels, one point per step (same order as radialV/radialDist)
y_rad_step = [allSteps.y].';

% Diverging blue-white-red colormap (no extra toolbox required)
n_cmap = 256;
cmap_div = [ (0:n_cmap/2-1)'/(n_cmap/2-1), (0:n_cmap/2-1)'/(n_cmap/2-1), ones(n_cmap/2,1); ...
    ones(n_cmap/2,1), (n_cmap/2-1:-1:0)'/(n_cmap/2-1), (n_cmap/2-1:-1:0)'/(n_cmap/2-1) ];

figure
imshow(I0_rgb); hold on
validMap = validRadial & abs(radialV*1e6) <= 5;   % same display window as the velocity map
scatter(x_rad_step(validMap), y_rad_step(validMap), 25, radialV(validMap)*1e6, 'filled')
colormap(gca, cmap_div); colorbar
caxis([-5 5])
title('Radial velocity map (blue = away from grain | red = toward grain)')
saveas(gcf,'PostProcessingData/Color_mapRadialVelocity.png')
savefig( 'PostProcessingData/Color_mapRadialVelocity.fig')

%% ----------------------------------------------------------
% VELOCITY VECTORS (quiver overlay on the original image)
% Shows the actual displacement direction for each step
%% ----------------------------------------------------------
fprintf('Plotting velocity vectors...\n')

% Subsample to avoid overplotting
subsample = 5;   % plot 1 in every N steps

% Split by speed regime: slow (<= Brownian), medium, fast
speeds_all  = [allSteps.speed] * 1e6;   % um/s
vx_all      = [allSteps.vx]    * 1e6;   % um/s
vy_all      = [allSteps.vy]    * 1e6;
x_all       = [allSteps.x];
y_all       = [allSteps.y];

idx_slow   = speeds_all <= brownian_velocity*1e6;
idx_medium = speeds_all > brownian_velocity*1e6 & speeds_all <= 2;
idx_fast   = speeds_all > 2;

% Scale factor for the quiver arrows (tune visually)
arrow_scale = 3;   % seconds - arrow length = velocity x scale (um, converted to px)
px_per_um   = 1e-6 / px2m;

figure
imshow(I0, []); hold on
title('ACC velocity vectors (blue <= Brownian | cyan | red > 2 um/s)')

% Subsampled indices
si = 1:subsample:length(speeds_all);
si_slow   = si(idx_slow(si));
si_med    = si(idx_medium(si));
si_fast   = si(idx_fast(si));

% Draw arrows: u,v in pixels, so multiply (um/s x scale_s) by (px/um)
conv = arrow_scale * px_per_um;
quiver(x_all(si_slow),   y_all(si_slow),   vx_all(si_slow)*conv,   vy_all(si_slow)*conv,  0, 'Color',[0.3 0.5 1.0], 'LineWidth',0.5)
quiver(x_all(si_med),    y_all(si_med),    vx_all(si_med)*conv,    vy_all(si_med)*conv,   0, 'Color',[0 0.9 0.9],   'LineWidth',0.8)
quiver(x_all(si_fast),   y_all(si_fast),   vx_all(si_fast)*conv,   vy_all(si_fast)*conv,  0, 'Color',[1 0.2 0.1],   'LineWidth',1.2)

legend({'<= Brownian','Brownian-2 um/s','> 2 um/s'}, 'Location','northeastoutside')
saveas(gcf,'PostProcessingData/Velocity_vectors.png')
savefig( 'PostProcessingData/Velocity_vectors.fig')

%% ----------------------------------------------------------
% SCATTER: velocity vs distance to grain
%% ----------------------------------------------------------
figure
scatter(dist_to_calcite*1e6, velocity*1e6, 8, velocity*1e6, 'filled', 'MarkerFaceAlpha', 0.5)
colormap(jet); colorbar; caxis([0 2])
xlabel('Distance to calcite (um)'); ylabel('Velocity (um/s)')
title('Velocity vs distance to nearest grain')
saveas(gcf,'PostProcessingData/Velocity_vs_distance.png')
savefig( 'PostProcessingData/Velocity_vs_distance.fig')

%% ----------------------------------------------------------
% TRACKED POSITIONS
%% ----------------------------------------------------------
figure
imshow(I0,[]); hold on
scatter(xpos, ypos, 10, 'filled', 'MarkerFaceColor','y', 'MarkerEdgeColor','k')
title('Positions of all tracked ACC particles')
xlabel('x (pixels)'); ylabel('y (pixels)')
saveas(gcf,'PostProcessingData/TrackedPositions.png')
savefig( 'PostProcessingData/TrackedPositions.fig')

%% ----------------------------------------------------------
% ACC TRAJECTORIES (colour-coded)
%% ----------------------------------------------------------
figure
imshow(I0,[]); hold on
cmap = jet(length(tracks));
for k = 1:length(tracks)
    tr = tracks(k).data;
    if size(tr,1) < minTrackLen; continue; end
    plot(tr(:,2), tr(:,3), '-', 'Color', cmap(k,:), 'LineWidth',1)
end
title('ACC trajectories')
saveas(gcf,'PostProcessingData/ACC_trajectories.png')
savefig( 'PostProcessingData/ACC_trajectories.fig')

%% ----------------------------------------------------------
% BROWNIAN COMPARISON (velocity distribution)
%% ----------------------------------------------------------
figure
histogram(velocity*1e6, 50, 'Normalization','probability')
hold on
xline(brownian_velocity*1e6, 'r', 'LineWidth', 2, 'Label','Brownian ref.')
xlabel('Velocity (um/s)'); ylabel('Probability')
title('Velocity distribution vs Brownian reference')
saveas(gcf,'PostProcessingData/Brownian.png')
savefig( 'PostProcessingData/Brownian.fig')

%% ----------------------------------------------------------
% DETECTIONS OVERLAY
%% ----------------------------------------------------------
figure
imshow(I0,[]); hold on
h1 = imshow(cat(3, ones(size(I0)), zeros(size(I0)), zeros(size(I0))));
set(h1,'AlphaData', grainMask(:,:,1)*0.3)
acc_all = any(ACCmask, 3);
h2 = imshow(cat(3, ones(size(I0)), ones(size(I0)), zeros(size(I0))));
set(h2,'AlphaData', acc_all*0.3)
title('Calcite (red) and ACC (yellow)')
saveas(gcf,'PostProcessingData/Detections.png')
savefig( 'PostProcessingData/Detections.fig')

%% ----------------------------------------------------------
% MEAN VELOCITY vs DISTANCE (binned, one curve per grain)
%% ----------------------------------------------------------
fprintf('Computing mean velocity vs distance per grain...\n')

firstFrameGrains = grainProps{1};
if isempty(firstFrameGrains)
    warning('No grains detected in frame 1 - skipping velocity-vs-distance plot')
else
    grain_positions = cat(1, firstFrameGrains.Centroid);
    bin_edges   = 0:10:100;
    bin_centers = bin_edges(1:end-1) + 5;
    nBins = length(bin_centers);
    nGrains = size(grain_positions,1);

    all_mean_v = NaN(nBins, nGrains);
    all_std_v  = NaN(nBins, nGrains);

    xpos_um = xpos * px2m * 1e6;
    ypos_um = ypos * px2m * 1e6;

    for gi = 1:nGrains
        gx_i = grain_positions(gi,1) * px2m * 1e6;
        gy_i = grain_positions(gi,2) * px2m * 1e6;
        d2g  = sqrt((xpos_um - gx_i).^2 + (ypos_um - gy_i).^2);

        for bi = 1:nBins
            in_bin = d2g >= bin_edges(bi) & d2g < bin_edges(bi+1);
            if sum(in_bin) > 0
                all_mean_v(bi, gi) = mean(velocity(in_bin)*1e6);
                all_std_v( bi, gi) = std( velocity(in_bin)*1e6);
            end
        end
    end

    figure; hold on
    colors = jet(nGrains);
    for gi = 1:nGrains
        valid = ~isnan(all_mean_v(:,gi));
        if sum(valid) > 0
            errorbar(bin_centers(valid), all_mean_v(valid,gi), all_std_v(valid,gi), ...
                'o-', 'Color', colors(gi,:), 'LineWidth',1.5, ...
                'DisplayName', sprintf('Grain %d', gi))
        end
    end
    yline(brownian_velocity*1e6, 'k--', 'Brownian Velocity', 'LineWidth',1.5)
    xlabel('Distance from grain (um)'); ylabel('Mean velocity (um/s)')
    title('Mean ACC velocity vs. distance for all grains')
    legend('Location','bestoutside')
    grid on
    saveas(gcf,'PostProcessingData/MeanVelocity_vs_Distance_AllGrains.png')
    savefig( 'PostProcessingData/MeanVelocity_vs_Distance_AllGrains.fig')
end

%% ----------------------------------------------------------
% CALCITE GRAIN GROWTH (matched across frames)
%% ----------------------------------------------------------
fprintf('Matching and fitting grain growth...\n')

matchedGrains = struct('ID',{}, 'Centroids',{}, 'Areas',{}, 'Frames',{});
fg = grainProps{1};
for g = 1:length(fg)
    matchedGrains(g).ID        = g;
    matchedGrains(g).Centroids = fg(g).Centroid;
    matchedGrains(g).Areas     = fg(g).Area;
    matchedGrains(g).Frames    = 1;
end

for t = 2:nFrames
    cg = grainProps{t};
    nxtID = length(matchedGrains)+1;
    for g = 1:length(cg)
        c   = cg(g).Centroid;
        dists = arrayfun(@(m) norm(c - m.Centroids(end,:)), matchedGrains);
        [dmin, mi] = min(dists);
        if dmin < 20
            matchedGrains(mi).Centroids = [matchedGrains(mi).Centroids; c];
            matchedGrains(mi).Areas     = [matchedGrains(mi).Areas; cg(g).Area];
            matchedGrains(mi).Frames    = [matchedGrains(mi).Frames; t];
        else
            matchedGrains(nxtID).ID        = nxtID;
            matchedGrains(nxtID).Centroids = c;
            matchedGrains(nxtID).Areas     = cg(g).Area;
            matchedGrains(nxtID).Frames    = t;
            nxtID = nxtID + 1;
        end
    end
end

growthTable = table();
figure; hold on
for g = 1:length(matchedGrains)
    if length(matchedGrains(g).Frames) < 2; continue; end
    time_s   = matchedGrains(g).Frames * dt;
    area_um2 = matchedGrains(g).Areas * (px2m*1e6)^2;
    p        = polyfit(time_s, area_um2', 1);
    growthRate_um2s = p(1);

    plot(time_s, area_um2, 'o-', 'DisplayName', ...
        sprintf('G%d: %.2f um^2/s', matchedGrains(g).ID, growthRate_um2s))

    row = table(matchedGrains(g).ID, growthRate_um2s, area_um2(1), area_um2(end), ...
        length(matchedGrains(g).Frames), ...
        'VariableNames',{'GrainID','GrowthRate_um2s','InitArea_um2','FinalArea_um2','nFrames'});
    growthTable = [growthTable; row];
end
xlabel('Time (s)'); ylabel('Area (um^2)')
title('Matched calcite grain growth over time')
legend('Location','eastoutside')
saveas(gcf,'PostProcessingData/CalciteGrowthCurves_Matched.png')
savefig( 'PostProcessingData/CalciteGrowthCurves_Matched.fig')
writetable(growthTable,'PostProcessingData/CalciteGrowthRates_Matched.txt')

%% ----------------------------------------------------------
% RADIAL VELOCITY DISTRIBUTION
%% ----------------------------------------------------------
fprintf('Plotting radial velocity distribution...\n')

radialV_valid_ums = radialV(validRadial) * 1e6;   % um/s, + = toward the grain

figure
histogram(radialV_valid_ums, 50, 'Normalization','probability', ...
    'FaceColor',[0.26 0.47 0.70], 'FaceAlpha',0.75, 'EdgeColor','w')
hold on
xline(0, 'k-', 'LineWidth', 1.5)
xline( brownian_velocity*1e6, 'r--', 'LineWidth', 1.5, 'Label','+Brownian')
xline(-brownian_velocity*1e6, 'r--', 'LineWidth', 1.5, 'Label','-Brownian')
xline(mean(radialV_valid_ums), 'b-', 'LineWidth', 1.5, 'Label', 'mean')
xlabel('Radial velocity (um/s)  [+ = toward grain, - = away]')
ylabel('Probability')
title(sprintf('Radial velocity distribution (n = %d, mean = %.3f um/s)', ...
    length(radialV_valid_ums), mean(radialV_valid_ums)))
saveas(gcf,'PostProcessingData/RadialVelocity_distribution.png')
savefig( 'PostProcessingData/RadialVelocity_distribution.fig')

% Simple statistical test: is the mean significantly different from zero?
n_rv    = length(radialV_valid_ums);
mean_rv = mean(radialV_valid_ums);
std_rv  = std(radialV_valid_ums);
sem_rv  = std_rv / sqrt(n_rv);
t_rv    = mean_rv / sem_rv;
p_rv    = 2 * (1 - normcdf(abs(t_rv)));   % large-sample normal approximation

fprintf('Radial velocity: mean = %.4f um/s, SEM = %.4f, z = %.2f, p = %.3e\n', ...
    mean_rv, sem_rv, t_rv, p_rv)
if p_rv < 0.05
    fprintf('  -> Significant mean radial bias (p < 0.05)\n')
else
    fprintf('  -> No significant mean radial bias\n')
end

fprintf('\n=== Analysis complete ===\n')
fprintf('Output figures saved in PostProcessingData/\n')
fprintf('MSD exponent alpha = %.3f\n', alpha)

%% ----------------------------------------------------------
% LOCAL FUNCTION: directionality test + figure for a subset of steps
%% ----------------------------------------------------------
function stats = directionalityTest(angleSub, label, outFolder)

    n = length(angleSub);
    if n < 10
        warning('Too few steps (%d) for group "%s" - test skipped.', n, label)
        stats = struct('label',label,'n',n,'mean_cos',NaN,'z',NaN,'p',NaN, ...
                        'mean_cos2',NaN,'z2',NaN,'p2',NaN);
        return
    end

    % --- Test 1: net directional bias (toward/away from the grain) ---
    cos_angles = cosd(angleSub);
    mean_cos   = mean(cos_angles);
    std_H0     = 1 / sqrt(2);
    std_mean   = std_H0 / sqrt(n);
    z_score    = mean_cos / std_mean;
    p_val      = 2 * (1 - normcdf(abs(z_score)));

    % --- Test 2: axial alignment (radial vs tangential, direction-agnostic) ---
    cos2_angles = cosd(2*angleSub);
    mean_cos2   = mean(cos2_angles);
    std_mean2   = std_H0 / sqrt(n);   % same variance under H0
    z2_score    = mean_cos2 / std_mean2;
    p2_val      = 2 * (1 - normcdf(abs(z2_score)));

    if mean_cos > 0
        dstr = 'bias toward the grain';
    elseif mean_cos < 0
        dstr = 'bias away from the grain';
    else
        dstr = 'isotropic';
    end

    if mean_cos2 > 0
        dstr2 = 'radial alignment (toward OR away, no net direction)';
    elseif mean_cos2 < 0
        dstr2 = 'tangential alignment';
    else
        dstr2 = 'no axial alignment';
    end

    fprintf('--- Directionality [%s] ---\n', label)
    fprintf('  n = %d steps\n', n)
    fprintf('  [Net bias]        mean(cos theta)  = %.4f  [%s], z=%.2f, p=%.2e\n', ...
        mean_cos, dstr, z_score, p_val)
    fprintf('  [Axial alignment] mean(cos 2theta) = %.4f  [%s], z=%.2f, p=%.2e\n', ...
        mean_cos2, dstr2, z2_score, p2_val)
    if p_val < 0.05
        fprintf('  -> Significant net bias (p < 0.05)\n')
    else
        fprintf('  -> No significant net bias\n')
    end
    if p2_val < 0.05
        fprintf('  -> Significant axial alignment (p < 0.05)\n\n')
    else
        fprintf('  -> No significant axial alignment\n\n')
    end

    % --- Figure ---
    fig = figure('Name', ['Directionality - ' label], 'Position',[100 100 700 520]);

    ax1 = subplot(1,2,1);
    delete(ax1);
    ax1 = polaraxes('Position', get(subplot(1,2,1,'replace'), 'Position'));
    polarhistogram(ax1, deg2rad(angleSub), 36, ...
        'Normalization', 'probability', ...
        'FaceColor', [0.26 0.47 0.70], 'FaceAlpha', 0.75, 'EdgeColor', 'w')
    ax1.ThetaLim = [0 180]; ax1.ThetaZeroLocation = 'right';
    ax1.ThetaDir = 'counterclockwise'; ax1.ThetaTick = 0:30:180;

    n_bins  = 36; ref_val = 1/n_bins;
    hold(ax1,'on')
    theta_ref = linspace(0, pi, 200);
    polarplot(ax1, theta_ref, repmat(ref_val,size(theta_ref)), 'r--', 'LineWidth',1.4)
    hold(ax1,'off')
    title(ax1, {'Angular distribution', 'theta = 0 deg: toward grain | 180 deg: away'}, 'FontSize',9)

    ax2 = subplot(1,2,2);
    histogram(angleSub, 36, 'Normalization','probability', ...
        'FaceColor',[0.26 0.47 0.70], 'FaceAlpha',0.75, 'EdgeColor','w')
    hold on
    yline(ref_val, 'r--', 'LineWidth',1.4, 'Label','Isotropic')
    xline(90, 'k:', 'LineWidth',1.2)
    hold off
    xlim([0 180]); xticks(0:30:180)
    xlabel('theta (deg)  -  0 deg = toward grain,  180 deg = away')
    ylabel('Probability')
    title('Angular distribution (linear)', 'FontSize',9)

    % Annotate with both test statistics
    text(5, max(ylim)*0.92, sprintf(['mean(cos theta) = %.3f, p = %.2e\n' ...
        'mean(cos 2theta) = %.3f, p = %.2e\nn = %d'], ...
        mean_cos, p_val, mean_cos2, p2_val, n), ...
        'FontSize',8, 'VerticalAlignment','top', ...
        'BackgroundColor',[1 1 1 0.7], 'EdgeColor',[0.7 0.7 0.7])

    sgtitle(sprintf('Directionality [%s] - %d steps analysed', label, n), 'FontSize',11)

    safeLabel = matlab.lang.makeValidName(label);
    saveas(fig, fullfile(outFolder, ['Directionality_' safeLabel '_polar.png']))
    savefig(fig, fullfile(outFolder, ['Directionality_' safeLabel '.fig']))

    stats = struct('label',label, 'n',n, ...
        'mean_cos',mean_cos, 'z',z_score, 'p',p_val, ...
        'mean_cos2',mean_cos2, 'z2',z2_score, 'p2',p2_val);
end
