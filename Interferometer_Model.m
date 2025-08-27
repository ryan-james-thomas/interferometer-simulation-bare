classdef Interferometer_Model < handle
    properties
        %
        % Objects
        %
        sample
        light
        pulses
        platform
        %
        % Trajectory information
        %
        acceleration
        %
        % Interferometer parameters
        %
        dt
        az_estimate
        t0
        Tint
        laser_frequency
        phase_scan
        enable_debug
        error_control
        use_projectors
        use_parasitic_ports
        %
        % Output values
        %
        populations
        nlf
        phase_offset
        contrast
        frac_rem
        az_meas
        debug
    end
    
    properties(Access = protected)
        delayed_path
        advanced_path
        upper_parasitic_path
        lower_parasitic_path
        
        position
        velocity
    end
    
    
    methods
        function self = Interferometer_Model(number_of_atoms)
            self.light = Atom_Light_Interaction([1,0],Laser_Beam(),[2,0],Laser_Beam,-5.5e9);
            self.sample = Atomic_Sample(number_of_atoms);
            self.platform = Platform;
            
            self.light.set_parent(self);
            self.sample.set_parent(self);
            
            self.acceleration = [0,0,const.g];
            
            self.dt = 1e-6;
            self.t0 = 5e-3;
            self.Tint = 10e-3;
            self.init_pulses;
            self.set_pulses('shape',Interferometer_Pulse.SHAPE_SQUARE,'duration',15e-6,...
                't0',self.t0,'T',self.Tint);
            
            self.enable_debug = false;
            self.error_control = Interferometer_Error_Control;
            self.use_projectors = true;
            self.use_parasitic_ports = false;
        end
        
        function self = init_pulses(self,varargin)
            self.pulses = Interferometer_Pulse;
            self.pulses(2) = Interferometer_Pulse;
            self.pulses(3) = Interferometer_Pulse;
            self.set_pulses(varargin{:});
        end
        
        function self = set_pulses(self,varargin)
            if mod(numel(varargin),2) ~= 0
                error('Arguments must appear in name/value pairs!');
            end
            
            pulse_shape = self.pulses(1).shape;
            pulse_duration = self.pulses(1).duration;
            for nn = 1:2:numel(varargin)
                v = varargin{nn + 1};
                switch lower(varargin{nn})
                    case 't0'
                        self.t0 = v;
                    case {'t','tint'}
                        self.Tint = v;
                    case 'shape'
                        pulse_shape = v;
                    case 'duration'
                        pulse_duration = v;
                    otherwise
                        error('Unsupported option ''%s''',varargin{nn});
                end
            end
            
            self.pulses.set('shape',pulse_shape,'duration',pulse_duration,'center_time',self.t0 + pulse_duration/2,'phase',0);
            self.pulses(2).set('shape',pulse_shape,'duration',2*pulse_duration,'center_time',self.t0 + self.Tint + 2*pulse_duration,'phase',0);
            self.pulses(3).set('shape',pulse_shape,'duration',pulse_duration,'center_time',self.t0 + 2*self.Tint + 3.5*pulse_duration,'phase',0);
            
%             self.pulses.set('shape',pulse_shape,'duration',pulse_duration,'center_time',self.t0,'phase',0);
%             self.pulses(2).set('shape',pulse_shape,'duration',2*pulse_duration,'center_time',self.t0 + self.Tint,'phase',0);
%             self.pulses(3).set('shape',pulse_shape,'duration',pulse_duration,'center_time',self.t0 + 2*self.Tint,'phase',0);
        end
        
        function [r,v] = get_motion(self,t)
            t = t(:);
            r = 0.5*[self.acceleration(1)*t.^2,self.acceleration(2)*t.^2,self.acceleration(3)*t.^2];
            v = [self.acceleration(1)*t,self.acceleration(2)*t,self.acceleration(3)*t];
        end

        function self = evolve_pulse(self,t,pulse_envelope,apply_projection)
            proj_slow = [1 0;0 0];
            proj_fast = [0 0;0 1];
            [rp,vp] = self.platform.motion(t);
            rext = 0.5*[self.acceleration(1)*t.^2,self.acceleration(2)*t.^2,self.acceleration(3)*t.^2];
            vext = [self.acceleration(1)*t,self.acceleration(2)*t,self.acceleration(3)*t];
%             laser_detuning = self.light.f0 + self.light.keff*self.az_estimate*t;
            %
            % Loop over all the atoms
            %
            for nn = 1:self.sample.number_of_atoms
                r = self.position(nn,:) + repmat(self.velocity(nn,:),numel(t),1).*t + rext - rp;
                v = self.velocity(nn,:) + vext - vp;

                rabi = pulse_envelope.*self.light.rabi(r);               
                detuning = const.hbar*self.light.keff^2/(2*self.sample.atoms(nn).mass) + self.light.stark(r) - self.light.f0 + self.light.keff*(v(:,3) - self.az_estimate*t);

                U = evolve_pulse(self.dt,rabi,detuning);
                if apply_projection && self.use_projectors
                    if self.use_parasitic_ports
                        %Calculation of parasitic ports has to occur first
                        %because they need to use the input advanced and
                        %delayed path states
                        self.upper_parasitic_path(:,nn) = proj_fast*U*proj_fast*self.advanced_path(:,nn);
                        self.lower_parasitic_path(:,nn) = proj_slow*U*proj_slow*self.delayed_path(:,nn);
                    end
                    self.delayed_path(:,nn) = proj_fast*U*proj_slow*self.delayed_path(:,nn);
                    self.advanced_path(:,nn) = proj_slow*U*proj_fast*self.advanced_path(:,nn);
                else
                    self.delayed_path(:,nn) = U*self.delayed_path(:,nn);
                    self.advanced_path(:,nn) = U*self.advanced_path(:,nn);
                    
                    self.upper_parasitic_path(:,nn) = U*self.upper_parasitic_path(:,nn);
                    self.lower_parasitic_path(:,nn) = U*self.lower_parasitic_path(:,nn);
                end
            end
        end
        
        function self = evolve_free(self,t)
            rp = self.platform.motion(t);
            rext = 0.5*[self.acceleration(1)*t.^2,self.acceleration(2)*t.^2,self.acceleration(3)*t.^2];
%             ph = self.light.f0*t + 0.5*self.light.keff*self.az_estimate*t.^2;
            for nn = 1:self.sample.number_of_atoms
                r = repmat(self.sample.atoms(nn).velocity,numel(t),1).*t + rext - rp;
                U = eye(2);
%                 U(2,2) = exp(1i*self.light.keff*(r(2,3) - r(1,3)) - 1i*(ph(2) - ph(1)));
                U(2,2) = exp(-1i*self.light.f0.*(t(2) - t(1)) + 1i*self.light.keff*(r(2,3) - r(1,3) - 0.5*self.az_estimate*(t(2) + t(1))*(t(2) - t(1))));
                self.delayed_path(:,nn) = U*self.delayed_path(:,nn); 
                self.advanced_path(:,nn) = U*self.advanced_path(:,nn);
            end
        end
        
        function P = get_single_output(self,ph)
            if nargin < 2
                ph = 0;
            end
            if self.enable_debug
                self.debug.time = {};
                self.debug.rabi = {};
                self.debug.stark = {};
                self.debug.field = {};
                self.debug.corr = {};
            end
            %
            % Initialize atoms at t = 0
            %
            self.sample.initialize;
            [t1,pulse_envelope1] = self.pulses(1).make_temporal_vectors(self.dt);
            [t2,pulse_envelope2] = self.pulses(2).make_temporal_vectors(self.dt);
            [t3,pulse_envelope3] = self.pulses(3).make_temporal_vectors(self.dt);
            %
            % Copy over states
            %
            [self.advanced_path,self.delayed_path,self.upper_parasitic_path,self.lower_parasitic_path] = deal(zeros(2,self.sample.number_of_atoms));
            [self.position,self.velocity] = deal(zeros(self.sample.number_of_atoms,3));
            for nn = 1:self.sample.number_of_atoms
                self.advanced_path(:,nn) = self.sample.atoms(nn).advanced_path;
                self.delayed_path(:,nn) = self.sample.atoms(nn).delayed_path;
                self.upper_parasitic_path(:,nn) = self.sample.atoms(nn).upper_parasitic_path;
                self.lower_parasitic_path(:,nn) = self.sample.atoms(nn).lower_parasitic_path;
                self.position(nn,:) = self.sample.atoms(nn).position;
                self.velocity(nn,:) = self.sample.atoms(nn).velocity;
            end
            %
            % Apply pulse 1
            %
            self.evolve_pulse(t1,pulse_envelope1,false);
            %
            % Free evolution between pulses 1 and 2
            %
            t = [t1(end);t2(1)];
            self.evolve_free(t);
            %
            % Apply pulse 2
            %
            self.evolve_pulse(t2,pulse_envelope2,true);
            %
            % Free evolution between pulses 2 and 3
            %
            t = [t2(end);t3(1)];
            self.evolve_free(t);
            %
            % Apply pulse 3
            %
            self.evolve_pulse(t3,pulse_envelope3*exp(1i*ph*pi/180),false);
            %
            % Compute populations
            %
%             for nn = 1:self.sample.number_of_atoms
%                 self.sample.atoms(nn).delayed_path = self.delayed_path(:,nn);
%                 self.sample.atoms(nn).advanced_path = self.advanced_path(:,nn);
%                 self.sample.atoms(nn).upper_parasitic_path = self.upper_parasitic_path(:,nn);
%                 self.sample.atoms(nn).lower_parasitic_path = self.lower_parasitic_path(:,nn);
%             end
            [P,Pupper,Plower] = self.calculate_mean_populations;
            if self.use_projectors && self.use_parasitic_ports
                P = P + Pupper + Plower;
            end
        end
        
        function [P,Pupper,Plower,S] = calculate_mean_populations(self)
            S = abs(self.delayed_path + self.advanced_path).^2;
            Supper = abs(self.upper_parasitic_path).^2;
            Slower = abs(self.lower_parasitic_path).^2;
            P = mean(S,2);
            Pupper = mean(Supper,2);
            Plower = mean(Slower,2);
        end
        
        function self = scan_fringe(self,phase_scan)
            if nargin > 1
                self.phase_scan = phase_scan;
            end
            self.populations = zeros(2,numel(self.phase_scan));
            
%             if self.enable_debug
%                 self.debug = interferometer_debug.empty;
%             end
            
            for nn = 1:numel(self.phase_scan)
%                 if self.enable_debug
%                     [self.populations(:,nn),self.debug(nn)] = self.get_single_output(self.phase_scan(nn));
%                 else
                    self.populations(:,nn) = self.get_single_output(self.phase_scan(nn));
%                 end
            end
            
        end
        
        function self = fit(self)
            if size(self.populations,2) >= 3
                self.nlf = nonlinfit(self.phase_scan,self.populations(2,:)./(self.populations(1,:) + self.populations(2,:)),1e-3);
                phi0 = self.light.keff*(self.acceleration(3) - self.az_estimate)*self.Tint^2*180/pi;
                self.nlf.setFitFunc(@(y0,C,x0,x) y0 - C/2*cosd(x + x0 + diff(self.pulses.get_phases,2)*180/pi));
                self.nlf.bounds2('y0',[0,1,0.5],'C',[0,1,0.9],'x0',[-180,180,phi0]);
                self.nlf.fit;
                self.frac_rem = 2*self.nlf.c(1,1);
                self.contrast = self.nlf.c(2,1);
                self.phase_offset = self.nlf.c(3,1);
            elseif size(self.populations,2) == 1
                self.frac_rem = NaN;
                self.contrast = NaN;
                self.phase_offset = sign(self.phase_scan)*asind(2*self.populations(2,1)/(self.populations(1,1) + self.populations(2,1)) - 1);
            end

%             if self.error_control.guoy_phase && self.error_control.propagation
%                 keff_rayleigh = self.light.keff + 0*2/abs(self.light.laser1.rayleigh_range);
%             else
%                 keff_rayleigh = self.light.keff;
%             end
            self.az_meas = self.phase_offset*pi/180/(self.light.keff*self.effective_time) + self.az_estimate;
        end
        
        function T = effective_time(self)
            tau = self.pulses(1).duration;
%             T = (self.Tint + tau/2)*(self.Tint + 2*tau*(2/pi - 3/4));
            T = (self.Tint + 2*tau)*(self.Tint + 4/pi*tau);
        end
        
    end
    
end