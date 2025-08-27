%
% Simple interferometer test
%
clear;
%% Define parameters
%
% Make model
%
model = Interferometer_Model(1);
%
% Set error control
%
model.error_control.pulse_area = 0;
model.error_control.stark_shift = 0;
model.error_control.guoy_phase = 0;
model.error_control.wavefront = 0;
model.error_control.propagation = 0;
%
% Set accelerations and interferometer time
%
model.dt = 1e-6;
% model.acceleration(3) = 0;
model.az_estimate = model.acceleration(3) + 1e-6;
model.set_pulses('t0',5e-3,'T',50e-3,'shape','square','duration',50e-6);
model.light.set_detuning(4.95e9);
model.light.laser1.waist = 12.5e-3;
model.light.laser2.waist = 12.5e-3;

model.use_projectors = 1;
model.use_parasitic_ports = 1;
%
% Set sample properties
%
model.sample.initial_position(3) = 0.1;
% model.sample.initial_size = 0.5e-3*[1,1,1];
% model.sample.initial_temperature = [1e-6,1e-6,100e-9];
%
% Set laser properties
%
L = 0.2;
model.light.laser1.position(3) = L;
model.light.laser2.position(3) = 2*L - model.light.laser1.position(3);
model.light.scale_powers_to_rabi(pi/(4*model.pulses(1).duration),1.72);
% model.light.calculate_intensity_ratio();
model.light.calculate_initial_detuning();


%% Solve
az = 1e-5*linspace(-1,1,21);
Ntest = numel(az);
Nruns = 1;
az_error = zeros(Nruns,Ntest);
contrast = zeros(Nruns,Ntest);
frac_rem = zeros(Nruns,Ntest);
ph = zeros(Nruns,Ntest);

% model.phase_scan = [-90,0,90];
model.phase_scan = (-90:45/2:90);
textprogressbar('RESET');
textprogressbar('Running...');
for mm = 1:Ntest
    model.acceleration(3) = const.g + az(mm);
    model.az_estimate = model.acceleration(3) + 1e-6;
%     model.az_estimate = const.g;
    for nn = 1:Nruns
        model.scan_fringe;
        model.fit;
        ph(nn,mm) = model.phase_offset;
        az_error(nn,mm) = model.az_meas - model.acceleration(3);
        contrast(nn,mm) = model.contrast./model.frac_rem;
        frac_rem(nn,mm) = model.frac_rem;
        textprogressbar((nn - 1 + (mm - 1)*Nruns)/(Nruns*Ntest)*100);
    end
end
textprogressbar('Done');
relative_sensitivity = 1./(contrast.*sqrt(frac_rem));
%%
if Nruns == 1 && Ntest == 1
    figure(1);clf;
    model.nlf.plot;
    fprintf('Measurement error = %.6e\n',model.az_meas - model.acceleration(3));
elseif Ntest == 1
    figure(2);clf;
    histogram(az_error,10);
    fprintf('Mean error = %.6e, Std. dev = %.6e\n',mean(az_error),std(az_error));
else
    figure(3);clf;
    subplot(1,2,1);
    plot(az,ph*pi/180,'o');
    plot_format('a_z [m/s^2]','Phase [rad]','',10);
    grid on;
    subplot(1,2,2);
    plot(az,az_error,'o');
    plot_format('a_z [m/s^2]','a_z error [m/s^2]','',10);
    grid on;
    
end
