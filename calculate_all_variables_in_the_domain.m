clc; close all; clear;

%% 1. LOAD DATA & INITIALIZE PARAMETERS
matFile = "PIVlab2.mat";
if exist(matFile, 'file')
    load(matFile); % Expects u_filtered and v_filtered cell arrays
else
    error('Data file "%s" not found. Please ensure it is in the path.', matFile);
end

image_folder  = 'PIV_Images';
image_prefix  = 'frame_t';
image_postfix = '.png';

nFrames = length(u_filtered);
dt      = 0.5;   % Time step
sigma   = 1;     % Gaussian smoothing factor

%% 2. GRIDS & POLAR BASIS SETUP
xt = linspace(16, 1008, 63);
yt = xt;
[X, Y] = meshgrid(xt, yt);
dx = xt(2) - xt(1);
dy = yt(2) - yt(1);
[ny, nx] = size(X);

% Downsampling for Lagrangian mesh video visualization
step_plot = 1; 
skip_x = 1:step_plot:nx;
skip_y = 1:step_plot:ny;

% Material tracking points (initialized at grid coordinates)
Xp = X; 
Yp = Y;
X0 = X;
Y0 = Y;

% Center for polar projection
cx = 510;
cy = 536;
r_inner = 102;

% Precompute polar unit vectors
RX = X - cx;
RY = Y - cy;
R  = sqrt(RX.^2 + RY.^2) + eps;
ex = RX ./ R;  % Radial unit vector
ey = RY ./ R;
tx = -ey;      % Tangential unit vector (CCW)
ty =  ex;

%% 3. STORAGE ALLOCATION (FULL GRID, FULL TIME)
U    = zeros(ny, nx, nFrames);
V    = zeros(ny, nx, nFrames);
Dx   = zeros(ny, nx, nFrames); % Lagrangian Displacement X
Dy   = zeros(ny, nx, nFrames); % Lagrangian Displacement Y
divU = zeros(ny, nx, nFrames);

Un   = zeros(ny, nx, nFrames);
Ut   = zeros(ny, nx, nFrames);
Dn   = zeros(ny, nx, nFrames);
Dt   = zeros(ny, nx, nFrames);

% Strain rate tensor & principal strain rates
D11      = zeros(ny, nx, nFrames);
D22      = zeros(ny, nx, nFrames);
D12      = zeros(ny, nx, nFrames);
D1       = zeros(ny, nx, nFrames);
D2       = zeros(ny, nx, nFrames);
Phi_rate = zeros(ny, nx, nFrames);

% Total Hencky strain tensor & principal values
E11        = zeros(ny, nx, nFrames);
E22        = zeros(ny, nx, nFrames);
E12        = zeros(ny, nx, nFrames);
E1         = zeros(ny, nx, nFrames);
E2         = zeros(ny, nx, nFrames);
Phi_strain = zeros(ny, nx, nFrames);

% Incremental Hencky strain tensor & principal values
dE11        = zeros(ny, nx, nFrames);
dE22        = zeros(ny, nx, nFrames);
dE12        = zeros(ny, nx, nFrames);
dE1         = zeros(ny, nx, nFrames);
dE2         = zeros(ny, nx, nFrames);
Phi_dstrain = zeros(ny, nx, nFrames);

%% 4. VIDEO WRITER SETUP
videoFileName = 'Lagrangian_Mesh_Kinematics.mp4';
vWriter = VideoWriter(videoFileName, 'MPEG-4');
vWriter.FrameRate = 10;
open(vWriter);

fig = figure('Position', [100, 100, 800, 800], 'Visible', 'on');

%% 5. MAIN TIME LOOP
for t = 1:nFrames
    fprintf('Processing Frame %d / %d...\n', t, nFrames);
    
    %% Velocity fields & Divergence
    u = imgaussfilt(u_filtered{t}, sigma);
    v = imgaussfilt(v_filtered{t}, sigma);
    U(:,:,t) = u;
    V(:,:,t) = v;
    
    [dux_dx, dux_dy] = gradient(u, dx, dy);
    [duy_dx, duy_dy] = gradient(v, dx, dy);
    divU(:,:,t) = dux_dx + duy_dy;
    
    %% 1. Lagrangian Material Advection & Displacement Integration
    % Interpolate velocity at current particle positions (Xp, Yp)
    up = double(interp2(X, Y, u, Xp, Yp, 'linear', 0));
    vp = double(interp2(X, Y, v, Xp, Yp, 'linear', 0));
    
    % Advect material particles forward
    Xp = Xp + up * dt;
    Yp = Yp + vp * dt;
    
    % Particle cumulative displacement from initial position
    dispX_p = Xp - X0;
    dispY_p = Yp - Y0;
    
    % Interpolate material displacement back onto the fixed grid (X, Y)
    F_dx = scatteredInterpolant(Xp(:), Yp(:), dispX_p(:), 'linear', 'nearest');
    F_dy = scatteredInterpolant(Xp(:), Yp(:), dispY_p(:), 'linear', 'nearest');
    
    Dx(:,:,t) = F_dx(X, Y);
    Dy(:,:,t) = F_dy(X, Y);
    
    %% 2. Instantaneous Strain Rate Tensor
    D11(:,:,t) = dux_dx;
    D22(:,:,t) = duy_dy;
    D12(:,:,t) = 0.5 * (dux_dy + duy_dx);
    
    for i = 1:ny
        for j = 1:nx
            Dmat = [D11(i,j,t), D12(i,j,t); ...
                    D12(i,j,t), D22(i,j,t)];
            [Vd, Dd] = eig(Dmat);
            ev = diag(Dd);
            
            [D1(i,j,t), idx] = max(ev);
            D2(i,j,t)        = min(ev);
            e1 = Vd(:, idx);
            Phi_rate(i,j,t)  = atan2(e1(2), e1(1));
        end
    end
    
    %% 3. Polar Components
    Un(:,:,t) = u .* ex + v .* ey;
    Ut(:,:,t) = u .* tx + v .* ty;
    Dn(:,:,t) = Dx(:,:,t) .* ex + Dy(:,:,t) .* ey;
    Dt(:,:,t) = Dx(:,:,t) .* tx + Dy(:,:,t) .* ty;
    
    %% 4. Incremental Hencky Strain
    dDx = u * dt;
    dDy = v * dt;
    [dDx_dx, dDx_dy] = gradient(dDx, dx, dy);
    [dDy_dx, dDy_dy] = gradient(dDy, dx, dy);
    
    for i = 1:ny
        for j = 1:nx
            dF = [1 + dDx_dx(i,j), dDx_dy(i,j); ...
                  dDy_dx(i,j), 1 + dDy_dy(i,j)];
            Cinc = dF.' * dF;
            dEh = 0.5 * logm(Cinc);
            
            dE11(i,j,t) = dEh(1,1);
            dE22(i,j,t) = dEh(2,2);
            dE12(i,j,t) = dEh(1,2);
            
            [Vh, Dh] = eig(dEh);
            ev = diag(Dh);
            [dE1(i,j,t), idx] = max(ev);
            dE2(i,j,t)        = min(ev);
            e1 = Vh(:, idx);
            Phi_dstrain(i,j,t) = atan2(e1(2), e1(1));
        end
    end
    
    %% 5. Total Cumulative Hencky Strain (based on Lagrangian Dx, Dy)
    [dDx_dx, dDx_dy] = gradient(Dx(:,:,t), dx, dy);
    [dDy_dx, dDy_dy] = gradient(Dy(:,:,t), dx, dy);
    
    for i = 1:ny
        for j = 1:nx
            F = [1 + dDx_dx(i,j), dDx_dy(i,j); ...
                 dDy_dx(i,j), 1 + dDy_dy(i,j)];
            C = F.' * F;
            Eh = 0.5 * logm(C);
            
            E11(i,j,t) = Eh(1,1);
            E22(i,j,t) = Eh(2,2);
            E12(i,j,t) = Eh(1,2);
            
            [Vh, Dh] = eig(Eh);
            ev = diag(Dh);
            [E1(i,j,t), idx] = max(ev);
            E2(i,j,t)        = min(ev);
            e1 = Vh(:, idx);
            Phi_strain(i,j,t) = atan2(e1(2), e1(1));
        end
    end
    
    %% 6. VISUALIZATION & VIDEO FRAME GENERATION
    img_name = sprintf('%s/%s%03d%s', image_folder, image_prefix, t, image_postfix);
    
    clf(fig);
    ax = axes;
    if exist(img_name, 'file')
        img = 255 - im2uint8(imread(img_name));
        imagesc(ax, img); colormap(ax, 'gray'); hold on;
    else
        imagesc(ax, xt, yt, sqrt(u.^2 + v.^2)); colormap(ax, 'parula'); hold on;
    end
    
    axis(ax, 'image'); 
    axis(ax, [min(xt) max(xt) min(yt) max(yt)]);
    title(ax, sprintf('Lagrangian Mesh Overlay - Frame %d / %d', t, nFrames), 'FontSize', 14);
    
    % Plot downsampled Lagrangian wireframe lines
    plot(ax, Xp(skip_y, skip_x)', Yp(skip_y, skip_x)', 'r-', 'LineWidth', 0.75); 
    plot(ax, Xp(skip_y, skip_x), Yp(skip_y, skip_x), 'r-', 'LineWidth', 0.75); 
    
    drawnow;
    
    frame = getframe(fig);
    writeVideo(vWriter, frame);
end

close(vWriter);
close(fig);

%% 6. SAVE ALL KINEMATIC & STRAIN VARIABLES
save('fullfield_lagrangian_kinematics_strain.mat', ...
    'U', 'V', 'Dx', 'Dy', 'Un', 'Ut', 'Dn', 'Dt', ...
    'divU', 'E11', 'E22', 'E12', 'E1', 'E2', 'Phi_strain', ...
    'dE11', 'dE22', 'dE12', 'dE1', 'dE2', 'Phi_dstrain', ...
    'D11', 'D22', 'D12', 'D1', 'D2', 'Phi_rate', ...
    'X', 'Y', 'cx', 'cy', 'dt', '-v7.3');

disp('DONE: All Lagrangian kinematics, Hencky strains, and video saved successfully.');
