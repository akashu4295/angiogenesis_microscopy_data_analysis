clc; close all; clear;

%% 1. LOAD DATA & INITIALIZE PARAMETERS
matFile = "PIVlab.mat";
if exist(matFile, 'file')
    load(matFile); % Expects u_filtered and v_filtered cell arrays
else
    error('Data file "%s" not found. Please ensure it is in the path.', matFile);
end

image_folder  = 'PIV_Images/png';
image_prefix  = 'frame_t';
image_postfix = '.png';
start_idx     = 1;
nFrames       = length(u_filtered);
dt            = 0.5;
sigma         = 1;

%% 2. GRIDS & CENTER SETUP
xt = linspace(16, 1008, 63);
yt = xt;
[X, Y] = meshgrid(xt, yt);
[ny, nx] = size(X);

cx = 510; 
cy = 536;
r_inner = 102;
r_outer = 300;

% Material grid tracking points (centered coordinates to match boundary space)
Xc = X - cx;
Yc = Y - cy;
Xp = Xc; 
Yp = Yc;
X0 = Xc;
Y0 = Yc;

%% 3. PARAMETERS & BOUNDARY GEOMETRY INITIALIZATION
Ntheta = 60;
sprout_thresh = 30;
theta = linspace(0, 2*pi, Ntheta+1);
theta(end) = [];
dtheta = 2*pi / Ntheta;

% Geometry from initial circle boundary
xb_raw = r_outer * cos(theta');
yb_raw = r_outer * sin(theta');
s = [0; cumsum(hypot(diff(xb_raw), diff(yb_raw)))];
s_res = linspace(0, s(end), Ntheta)';

% Material boundary points (these will advect with velocity)
xb = interp1(s, xb_raw, s_res, 'pchip');
yb = interp1(s, yb_raw, s_res, 'pchip');

%% 4. STORAGE ALLOCATION
Growth      = nan(nFrames, Ntheta);
dGdt        = nan(nFrames, Ntheta);
Un          = nan(nFrames, Ntheta);
Ut          = nan(nFrames, Ntheta);
Dn          = nan(nFrames, Ntheta);
Dt          = nan(nFrames, Ntheta);
Flux_inward = nan(nFrames, 1);
Flux_perim  = nan(nFrames, 1);
Flux_area   = nan(nFrames, 1);
Circ        = nan(nFrames, 1);

% Cumulative Hencky strain
E1         = nan(nFrames, Ntheta);
E2         = nan(nFrames, Ntheta);
Phi_strain = nan(nFrames, Ntheta);
Phi_rel    = nan(nFrames, Ntheta);

% Incremental Hencky strain
dE1         = nan(nFrames, Ntheta);
dE2         = nan(nFrames, Ntheta);
Phi_dstrain = nan(nFrames, Ntheta);

% Strain rate tensor
D1       = nan(nFrames, Ntheta);
D2       = nan(nFrames, Ntheta);
Phi_rate = nan(nFrames, Ntheta);

% Displacement fields (3D)
Dx = zeros(ny, nx, nFrames);
Dy = zeros(ny, nx, nFrames);

%% 5. FAR-FIELD MASK & DRIFT CORRECTION
ignore_edge  = 1;   % Discard outermost PIV points
border_width = 2;  

[rows, cols] = size(u_filtered{1});
far_field_mask = false(rows, cols);

r_start = ignore_edge + 1;
r_end   = rows - ignore_edge;
c_start = ignore_edge + 1;
c_end   = cols - ignore_edge;

far_field_mask(r_start:r_start+border_width-1, c_start:c_end) = true; % Top
far_field_mask(r_end-border_width+1:r_end, c_start:c_end)     = true; % Bottom
far_field_mask(r_start:r_end, c_start:c_start+border_width-1) = true; % Left
far_field_mask(r_start:r_end, c_end-border_width+1:c_end)     = true; % Right

% Precompute mean velocity fields for drift offset
v_mat = zeros(rows, cols, nFrames);
u_mat = zeros(rows, cols, nFrames);
for i = 1:nFrames
    v_mat(:,:,i) = v_filtered{i};
    u_mat(:,:,i) = u_filtered{i};
end
vm = mean(v_mat, 3);
um = mean(u_mat, 3);

u_far = um(far_field_mask & ~isnan(um));
v_far = vm(far_field_mask & ~isnan(vm));
umean_drift = mean(u_far);
vmean_drift = mean(v_far);

%% 6. MAIN LAGRANGIAN TIME LOOP
for t = 1:nFrames
    fprintf('Processing Frame %d / %d...\n', t, nFrames);
    
    % Smooth velocity fields and subtract stage drift
    u = imgaussfilt(u_filtered{t}, sigma) - umean_drift;
    v = imgaussfilt(v_filtered{t}, sigma) - vmean_drift;
    
    %% A. LAGRANGIAN PARTICLE ADVECT & DISPLACEMENT
    % 1. Advect general grid material points
    up = double(interp2(Xc, Yc, u, Xp, Yp, 'linear', 0));
    vp = double(interp2(Xc, Yc, v, Xp, Yp, 'linear', 0));
    Xp = Xp + up * dt;
    Yp = Yp + vp * dt;
    
    dispX_p = Xp - X0;
    dispY_p = Yp - Y0;
    
    % 2. Interpolate material displacement back onto fixed grid
    F_dx = scatteredInterpolant(Xp(:), Yp(:), dispX_p(:), 'linear', 'nearest');
    F_dy = scatteredInterpolant(Xp(:), Yp(:), dispY_p(:), 'linear', 'nearest');
    Dx(:,:,t) = F_dx(Xc, Yc);
    Dy(:,:,t) = F_dy(Xc, Yc);
    
    % 3. Advect material boundary points (xb, yb)
    ub_p = double(interp2(Xc, Yc, u, xb, yb, 'linear', 0));
    vb_p = double(interp2(Xc, Yc, v, xb, yb, 'linear', 0));
    xb = xb + ub_p * dt;
    yb = yb + vb_p * dt;
    
    % Recompute tangents and normals along deforming material boundary
    dx_b = gradient(xb); 
    dy_b = gradient(yb);
    ds   = hypot(dx_b, dy_b) + 1e-12;
    tx   = dx_b ./ ds; 
    ty   = dy_b ./ ds;
    nx_b =  ty;     
    ny_b = -tx;
    
    %% B. ANGIOGENESIS GROWTH SECTOR ANALYSIS
    img_name = sprintf('%s/%s%03d%s', image_folder, image_prefix, start_idx + (t - 1), image_postfix);
    if exist(img_name, 'file')
        img = im2uint8(imread(img_name));
        [XX, YY] = meshgrid(1:size(img, 2), 1:size(img, 1));
        RR = sqrt((XX - cx).^2 + (YY - cy).^2);
        TT = atan2(YY - cy, XX - cx); 
        TT(TT < 0) = TT(TT < 0) + 2*pi;
        annulus = (RR >= r_inner) & (RR <= r_outer);
        
        sprout_mask = (img > sprout_thresh) & annulus;
        for k = 1:Ntheta
            sector = annulus & TT >= theta(k) & TT < theta(k) + dtheta;
            if any(sector(:))
                Growth(t, k) = sum(sprout_mask(sector)) / sum(sector(:));
            end
        end
    end
    
    if t > 1
        dGdt(t, :) = (Growth(t, :) - Growth(t - 1, :)) / dt;
    end
    
    %% C. KINEMATIC & STRAIN CALCULATIONS AT MATERIAL BOUNDARY
    % Interpolate velocities & total displacements at boundary points
    u_b = interp2(Xc, Yc, u, xb, yb, 'linear', 0);
    v_b = interp2(Xc, Yc, v, xb, yb, 'linear', 0);
    dx_b_tot = interp2(Xc, Yc, Dx(:,:,t), xb, yb, 'linear', 0);
    dy_b_tot = interp2(Xc, Yc, Dy(:,:,t), xb, yb, 'linear', 0);
    
    un = u_b .* nx_b + v_b .* ny_b;
    ut = u_b .* tx   + v_b .* ty;
    disp_n = dx_b_tot .* nx_b + dy_b_tot .* ny_b;
    disp_t = dx_b_tot .* tx   + dy_b_tot .* ty;
    
    Un(t, :) = un; 
    Ut(t, :) = ut;
    Dn(t, :) = disp_n; 
    Dt(t, :) = disp_t;
    
    % Spatial gradients (Eulerian domain based on grid coordinates)
    [dDx_dx, dDx_dy] = gradient(Dx(:,:,t), xt, yt);
    [dDy_dx, dDy_dy] = gradient(Dy(:,:,t), xt, yt);
    [dux_dx, dux_dy] = gradient(u, xt, yt);
    [duy_dx, duy_dy] = gradient(v, xt, yt);
    
    % Interpolate gradients to material boundary points
    dDx_dx_b = interp2(Xc, Yc, dDx_dx, xb, yb, 'linear', 0);
    dDx_dy_b = interp2(Xc, Yc, dDx_dy, xb, yb, 'linear', 0);
    dDy_dx_b = interp2(Xc, Yc, dDy_dx, xb, yb, 'linear', 0);
    dDy_dy_b = interp2(Xc, Yc, dDy_dy, xb, yb, 'linear', 0);
    
    dux_dx_b = interp2(Xc, Yc, dux_dx, xb, yb, 'linear', 0);
    dux_dy_b = interp2(Xc, Yc, dux_dy, xb, yb, 'linear', 0);
    duy_dx_b = interp2(Xc, Yc, duy_dx, xb, yb, 'linear', 0);
    duy_dy_b = interp2(Xc, Yc, duy_dy, xb, yb, 'linear', 0);
    
    for k = 1:Ntheta
        % 1. Total Cumulative Hencky Strain
        F = [1 + dDx_dx_b(k), dDx_dy_b(k); ...
             dDy_dx_b(k), 1 + dDy_dy_b(k)];
        C = F.' * F;
        Eh = 0.5 * logm(C);
        [V_mat, D_mat] = eig(Eh); 
        ev = diag(D_mat);
        [E1(t, k), idx] = max(ev);
        E2(t, k) = min(ev);
        Phi_strain(t, k) = atan2(V_mat(2, idx), V_mat(1, idx));
        Phi_rel(t, k)    = acos(abs(V_mat(1, idx) * tx(k) + V_mat(2, idx) * ty(k)));
        
        % 2. Incremental Hencky Strain
        dF = [1 + dux_dx_b(k)*dt, dux_dy_b(k)*dt; ...
              duy_dx_b(k)*dt, 1 + duy_dy_b(k)*dt];
        Cinc = dF.' * dF;
        dEh = 0.5 * logm(Cinc);
        [Vd, Dd] = eig(dEh); 
        evd = diag(Dd);
        [dE1(t, k), id] = max(evd);
        dE2(t, k) = min(evd);
        Phi_dstrain(t, k) = atan2(Vd(2, id), Vd(1, id));
        
        % 3. Instantaneous Strain Rate Tensor
        Dmat = [dux_dx_b(k), 0.5*(dux_dy_b(k) + duy_dx_b(k)); ...
                0.5*(dux_dy_b(k) + duy_dx_b(k)), duy_dy_b(k)];
        [Vr, Dr] = eig(Dmat); 
        evr = diag(Dr);
        [D1(t, k), idr] = max(evr);
        D2(t, k) = min(evr);
        Phi_rate(t, k) = atan2(Vr(2, idr), Vr(1, idr));
    end
    
    % Integrated Fluxes
    Flux_inward(t) = sum(un .* ds);
    Circ(t)        = sum(ut .* ds);
    Flux_perim(t)  = Flux_inward(t) / (2 * pi * r_outer);
    Flux_area(t)   = Flux_inward(t) / (pi * r_outer^2);
end

%% 7. SAVE EVERYTHING
save('angiogenesis_growth_flux_lagrangian_strain.mat', ...
    'Growth', 'dGdt', 'theta', 'r_inner', 'r_outer', ...
    'Flux_inward', 'Flux_perim', 'Flux_area', 'Circ', ...
    'Un', 'Ut', 'Dn', 'Dt', 'Dx', 'Dy', ...
    'E1', 'E2', 'Phi_strain', 'Phi_rel', ...
    'dE1', 'dE2', 'Phi_dstrain', ...
    'D1', 'D2', 'Phi_rate', '-v7.3');

disp('DONE: Lagrangian growth, boundary flux, and Hencky strains saved successfully.');
