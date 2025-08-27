classdef Atom_Light_Interaction < handle
    properties
        state1      %|F,m_F> label for initial state
        state2      %|F,m_F> label for state connected by 2-photon transfer
        laser1      %LASER object representing laser mostly addressing state1
        laser2      %LASER object representing laser mostly addressing state2
        detuning    %One-photon detuning of the lasers in Hz
        power_ratio %Ratio of laser2.power/laser1.power
        
        f0          %Initial two-photon detuning
        tower_length%Distance between output coupler and retro-reflecting mirror
    end
    
    properties(SetAccess = protected)
        rabi_scale_factor
        stark_scale_factors
        transition
    end
    
    properties(Access = protected)
        parent
    end
    
    properties(Constant)
        SPECIES_RB87 = 'Rb87';
    end
    
    methods
        function self = Atom_Light_Interaction(state1,laser1,state2,laser2,detuning)
            %ATOM Creates an ATOM object
            %
            %   SELF = ATOM() Creates a default ATOM object with species
            %   'Rb87' and state1 [1,0] and state2 [2,0]
            %
            %   SELF = ATOM(SPECIES,STATE1,STATE2) creates an ATOM object
            %   with the given arguments
            %
            self.transition = Rb87Atom().D2;
            if nargin > 0
                self.state1 = state1;
                self.state2 = state2;
                self.laser1 = laser1;
                self.laser2 = laser2.set('direction',-1);
                self.set_detuning(detuning);
                self.compute_scale_factors;
                self.f0 = 0;
                self.power_ratio = 1;
            end
        end
        
        function self = set_parent(self,parent)
            self.parent = parent;
        end
        
        function self = copy(self,obj)
            if ~isa(obj,'Atom_Light_Interaction')
                error('Object to copy must be an Atom_Light_Interaction object');
            end
            self.parent = obj.parent;
            self.state1 = obj.state1;
            self.state2 = obj.state2;
            
            self.laser1 = Laser_Beam;
            self.laser1.copy(obj.laser1);
            self.laser1.set_parent(self);
            
            self.laser2 = Laser_Beam;
            self.laser2.copy(obj.laser2);
            self.laser2.set_parent(self);
            
            self.set_detuning(obj.detuning);
            self.compute_scale_factors;
            self.f0 = obj.f0;           
            self.power_ratio = obj.power_ratio;
        end
        
        function self = calculate_initial_detuning(self)
            self.f0 = const.hbar*self.keff.^2/(2*self.parent.sample.atoms(1).mass) + self.stark(mean(self.parent.sample.initial_position,1));
        end
        
        function R = calculate_intensity_ratio(self)
            f = diag(self.transition.excited.E);
            f = [f(1),f(4),f(8),f(14)];
            x = self.detuning;
            f1 = self.transition.ground.getE(self.state1(1),self.state1(2));
            f2 = self.transition.ground.getE(self.state2(1),self.state2(2));
            hfs = f2 - f1;
%             ac_E1 = 1./(8*(x - f(3) + hfs)) - 1./(8*(x - f(3))) + 1./(5*(x - f(4) + hfs)) + 1./(120*(x - f(2) + hfs)) - 5./(24*(x - f(2)));
%             ac_E2 = 1./(8*(x - f(3) - hfs)) - 1./(8*(x - f(3))) - 1./(5*(x - f(4))) + 5./(24*(x - f(2) - hfs)) - 1./(120*(x - f(2)));
            ac_E1 = 1/60./(x - f(2) + hfs) + 1/4./(x - f(3) + hfs) + 2/5./(x - f(4) + hfs) - 5/12./(x - f(2)) - 1/4./(x - f(3));
            ac_E2 = 1/60./(x - f(2)) + 1/4./(x - f(3)) + 2/5./(x - f(4)) - 5/12./(x - f(2) - hfs) - 1/4./(x - f(3) - hfs);

            R = -ac_E1./ac_E2;
            rabi_i = self.rabi(self.parent.sample.initial_position);
            self.scale_powers_to_rabi(rabi_i,R);
        end
        
        function self = set_detuning(self,detuning)
            self.detuning = detuning;
            f1 = self.transition.ground.getE(self.state1(1),self.state1(2));
            f2 = self.transition.ground.getE(self.state2(1),self.state2(2));
            
            self.laser1.set_frequency(const.c/self.transition.wavelength - f1 + self.detuning);
            self.laser2.set_frequency(const.c/self.transition.wavelength - f2 + self.detuning);
            self.compute_scale_factors;
        end
        
        function r = keff(self)
            r = self.laser2.k - self.laser1.k;
        end
        
        function self = reverse_k(self)
            waist_location = [self.laser1.position(3),self.laser2.position(3)];
            self.laser1.set_direction(-self.laser1.direction);
            self.laser2.set_direction(-self.laser2.direction);
            self.laser1.position(3) = waist_location(2);
            self.laser2.position(3) = waist_location(1);
            self.calculate_initial_detuning;
        end
        
        function self = scale_powers_to_rabi(self,rabi_in,ratio_in)
            if nargin < 3
                ratio_in = self.calculate_intensity_ratio();
                if ratio_in <= 0
                    error('You must supply a ratio as the set detuning gives a negative intensity ratio!');
                end
            end
            self.power_ratio = ratio_in;
            self.laser1.power = 1;
            self.laser2.power = self.power_ratio;
            R = abs(self.rabi(mean(self.parent.sample.initial_position,1)));
            self.laser1.power = self.laser1.power*abs(rabi_in)/R;
            self.laser2.power = self.power_ratio*self.laser1.power;
        end
        
        function R = rabi(self,r,temporal_corrections)
            r0 = mean(self.parent.sample.initial_position,1);
            err = self.parent.error_control;
            if nargin < 3
                temporal_corrections = [1,1];
            end
            if err.pulse_area && err.wavefront && err.guoy_phase && err.propagation
                E1 = self.laser1.field(r).*temporal_corrections(:,1);
                E2 = conj(self.laser2.field(r).*temporal_corrections(:,2));
                R = E1.*E2;
            elseif err.pulse_area
                E1 = self.laser1.field(r,err).*temporal_corrections(:,1);
                E2 = conj(self.laser2.field(r,err).*temporal_corrections(:,2));
                R = E1.*E2;
            elseif err.wavefront || err.guoy_phase
                Rmag = self.laser1.field(r0,err).*conj(self.laser2.field(r0,err));
                R = Rmag.*exp(1i*angle(self.laser1.field(r,err).*conj(self.laser2.field(r,err))));
            else
                R = self.laser1.field(r0,err).*conj(self.laser2.field(r0,err));
            end
            R = self.rabi_scale_factor*R;

        end
        
        function S = stark(self,r,temporal_corrections)
            if ~self.parent.error_control.stark_shift
                S = zeros(size(r,1),1);
            else
                if nargin > 2
                    E1 = temporal_corrections(:,1).*self.laser1.field(r,self.parent.error_control);
                    E2 = temporal_corrections(:,2).*self.laser2.field(r,self.parent.error_control);
                else
                    E1 = self.laser1.field(r,self.parent.error_control);
                    E2 = self.laser2.field(r,self.parent.error_control);
                end
                S = (self.stark_scale_factors(1,1) - self.stark_scale_factors(2,1))*abs(E1).^2 ...
                    - (self.stark_scale_factors(2,2) - self.stark_scale_factors(1,2))*abs(E2).^2;
            end
        end
        
        function [R,S] = compute_scale_factors(self)
            t = self.transition;
            self.rabi_scale_factor = 0;
            self.stark_scale_factors = zeros(2,2);
            
            [f1,idx1] = t.ground.getE(self.state1(1),self.state1(2));
            [f2,idx2] = t.ground.getE(self.state2(1),self.state2(2));
            excited_state_frequencies = diag(t.excited.E);
            
            for e = 1:t.excited.numStates
                current_detuning = 2*pi*(self.detuning - excited_state_frequencies(e));
                %
                % Compute the two-photon Rabi scale factor
                %
                d1e = t.dipole(idx1,t.ground.numStates + e);
                q1e = t.qMatrix(idx1,t.ground.numStates + e);
                d2e = t.dipole(idx2,t.ground.numStates + e);
                q2e = t.qMatrix(idx2,t.ground.numStates + e);
                if (q1e ~= 0) && (q2e ~= 0)
                    self.rabi_scale_factor = self.rabi_scale_factor + const.hbar^-2*(self.laser1.polarisation(q1e)*d1e)*conj(self.laser2.polarisation(q2e)*d2e)/current_detuning;
                end
                
                %
                % Compute the AC Stark shift scale factors
                %
                if q1e ~= 0
                    self.stark_scale_factors(1,1) = self.stark_scale_factors(1,1) + const.hbar^-2*abs(self.laser1.polarisation(q1e)*d1e)^2/current_detuning;
                    self.stark_scale_factors(1,2) = self.stark_scale_factors(1,2) + const.hbar^-2*abs(self.laser2.polarisation(q1e)*d1e)^2/(current_detuning + 2*pi*(f1 - f2));
                end
                
                if q2e ~= 0
                    self.stark_scale_factors(2,2) = self.stark_scale_factors(2,2) + const.hbar^-2*abs(self.laser2.polarisation(q2e)*d2e)^2/current_detuning;
                    self.stark_scale_factors(2,1) = self.stark_scale_factors(2,1) + const.hbar^-2*abs(self.laser1.polarisation(q2e)*d2e)^2/(current_detuning - 2*pi*(f1 - f2));
                end

            end
            R = self.rabi_scale_factor;
            S = self.stark_scale_factors;
        end
    end
    
end