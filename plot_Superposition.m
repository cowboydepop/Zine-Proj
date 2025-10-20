%% ===================== MAIN SCRIPT TO GENERATE ALL PLOTS =====================
% Just press "Run" to execute all sections sequentially.
% -----------------------------------------------------------------------------

%% Initialize
clear all; close all; clc;
fprintf('=== Starting simulation ===\n');

%% 1. Simulate wave superposition for different N (Figs 2-6)
fprintf('\n1. Generating wave superposition plots (N=2,4,16,32,64)...\n');
wavelength = 1; % microns
NA = 0.7;      % Numerical aperture
half_angle_deg = asind(NA);

% Uncomment to generate specific plots (slower if all are run)
ASR_wave_int(wavelength, half_angle_deg, 2);   % Fig 2 (N=2)
ASR_wave_int(wavelength, half_angle_deg, 4);   % Fig 3 (N=4)
ASR_wave_int(wavelength, half_angle_deg, 16);  % Fig 4 (N=16)
ASR_wave_int(wavelength, half_angle_deg, 32);  % Fig 5 (N=32)
ASR_wave_int(wavelength, half_angle_deg, 64);  % Fig 6-8 (N=64)

%% 2. Plot FWHM vs NA (Fig 9)
fprintf('\n2. Generating FWHM vs NA plot...\n');
FWHM_vs_NA();  % Calls the function to create Fig 9

%% 3. Check π phase shift (Figs 10-13)
fprintf('\n3. Checking π phase shift between t=0 and t=T/2...\n');
check_pi_phase_shift();  % Creates Figs 10-13

fprintf('\n=== All plots generated! ===\n');

%% ===================== SUPPORTING FUNCTIONS =====================
% -----------------------------------------------------------------
function ASR_wave_int(wav1, half_angle_deg, num_wav)
% Simulates wave superposition and plots irradiance/optical disturbance
half_angle_rad = deg2rad(half_angle_deg);
thetaz = linspace(-half_angle_rad, half_angle_rad, num_wav);
k = 2*pi/wav1;
kx = k*sin(thetaz);
kz = k*cos(thetaz);

% Spatial grid
Nx = 512; Nz = 512;
xrange = 10*wav1; zrange = 10*wav1;
x = linspace(-xrange, xrange, Nx);
z = linspace(-zrange, zrange, Nz);
[ZZ, XX] = meshgrid(z, x);

% Superposition
Usum = zeros(Nx, Nz);
omega = 2*pi*3e8/(wav1*1e-6);
for j = 1:num_wav
    Usum = Usum + exp(1i*(kx(j)*XX + kz(j)*ZZ));
end
Usum = Usum./max(abs(Usum(:)));

% Plot optical disturbance (real part)
figure;
imagesc(z, x, real(Usum));
axis xy; shading interp; colorbar;
xlabel('Distance (\mu m)'); ylabel('Distance (\mu m)');
title(sprintf('Optical Disturbance (N=%d)', num_wav));

% Plot irradiance
figure;
imagesc(z, x, abs(Usum).^2);
axis xy; shading interp; colorbar;
xlabel('Distance (\mu m)'); ylabel('Distance (\mu m)');
title(sprintf('Irradiance (N=%d)', num_wav));

% Line cuts (transverse/longitudinal)
[~, x0] = min(abs(x)); [~, z0] = min(abs(z));
I = abs(Usum).^2;

figure;
plot(x, I(:, z0), 'b-', 'LineWidth', 2);
xlabel('x (\mu m)'); ylabel('I(x, z=0)');
title(sprintf('Transverse Irradiance (N=%d)', num_wav));
grid on;

figure;
plot(z, I(x0, :), 'r-', 'LineWidth', 2);
xlabel('z (\mu m)'); ylabel('I(x=0, z)');
title(sprintf('Longitudinal Irradiance (N=%d)', num_wav));
grid on;
end

% -----------------------------------------------------------------
function FWHM_vs_NA()
% Plots FWHM vs NA (Fig 9)
wavl = 1; num_wav = 64;
NA_list = 0.1:0.1:0.7;
FWHM_x = zeros(size(NA_list));
FWHM_z = zeros(size(NA_list));

for k = 1:length(NA_list)
    NA = NA_list(k);
    half_angle = asin(NA);
    thetaz = linspace(-half_angle, half_angle, num_wav);
    kx = (2*pi/wavl)*sin(thetaz);
    kz = (2*pi/wavl)*cos(thetaz);
    
    % Spatial grid
    xrange = 6*wavl/NA; zrange = 15*wavl/NA;
    x = linspace(-xrange, xrange, 512);
    z = linspace(-zrange, zrange, 512);
    [ZZ, XX] = meshgrid(z, x);
    
    % Superposition
    Usum = zeros(512, 512);
    for j = 1:num_wav
        Usum = Usum + exp(1i*(kx(j)*XX + kz(j)*ZZ));
    end
    Usum = Usum./max(abs(Usum(:)));
    I = abs(Usum).^2;
    
    % FWHM calculation
    [~, x0] = min(abs(x)); [~, z0] = min(abs(z));
    FWHM_x(k) = fwhm(x, I(:, z0));
    FWHM_z(k) = fwhm(z, I(x0, :));
end

% Plot results
figure;
plot(NA_list, FWHM_x, 'o-b', 'LineWidth', 1.5); hold on;
plot(NA_list, FWHM_z, 's-r', 'LineWidth', 1.5);
xlabel('Numerical Aperture (NA)'); ylabel('FWHM (\mu m)');
title('FWHM vs NA'); legend('Transverse', 'Longitudinal');
grid on;
end

% -----------------------------------------------------------------
function check_pi_phase_shift()
% Checks π phase shift between t=0 and t=T/2 (Figs 10-13)
wav1 = 1; NA = 0.7;
half_angle_deg = asind(NA);
num_wav = 2; % Try 2 or 64

% Wave parameters
k = 2*pi/wav1;
thetaz = linspace(-deg2rad(half_angle_deg), deg2rad(half_angle_deg), num_wav);
kx = k*sin(thetaz); kz = k*cos(thetaz);
omega = 2*pi*3e8/(wav1*1e-6); T = 2*pi/omega;

% Spatial grid
x = linspace(-10*wav1, 10*wav1, 512);
z = linspace(-10*wav1, 10*wav1, 512);
[ZZ, XX] = meshgrid(z, x);

% Compute at t=0 and t=T/2
Usum_t0 = zeros(size(XX));
Usum_tT2 = zeros(size(XX));
for j = 1:num_wav
    Usum_t0 = Usum_t0 + exp(1i*(kx(j)*XX + kz(j)*ZZ));
    Usum_tT2 = Usum_tT2 + exp(1i*(kx(j)*XX + kz(j)*ZZ - omega*T/2));
end

% Plot optical disturbance
figure;
imagesc(z, x, real(Usum_t0));
title(sprintf('Optical Disturbance (N=%d, t=0)', num_wav));
axis xy; colorbar;

figure;
imagesc(z, x, real(Usum_tT2));
title(sprintf('Optical Disturbance (N=%d, t=T/2)', num_wav));
axis xy; colorbar;

% Verify π phase shift
diff = max(abs(real(Usum_tT2) + real(Usum_t0)));
fprintf('Max difference (should be ≈0 for π shift): %.2e\n', diff);
end

% -----------------------------------------------------------------
function width = fwhm(x, y)
% Helper function to calculate FWHM
y = y/max(y);
idx = find(y >= 0.5);
if isempty(idx)
    width = NaN;
else
    width = x(idx(end)) - x(idx(1));
end
end
