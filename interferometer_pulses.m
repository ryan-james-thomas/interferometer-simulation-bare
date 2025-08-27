classdef interferometer_pulses < handle
    properties
        %
        % Input values
        %
        pulse_duration          %pi/2 pulse duration
        pulse_shape             %Pulse shape
        t0                      %Time of first pulse
        T                       %Pulse separation times
        pulse_center_times      %Times at which the center of each pulse occurs
        
        number_of_pulses
        applied_phases
        rabi_scale
        duration_scale
        
        %
        % Output values
        %
        time
        rabi
        projector_times
    end
    
    properties(Constant)
        SHAPE_SQUARE = 'square';
        SHAPE_GAUSSIAN = 'gaussian';
    end
    
    methods
        function self = interferometer_pulses(number_of_pulses,pulse_duration,pulse_shape,t0,T)
            if nargin > 0
                self.number_of_pulses = number_of_pulses;
                self.pulse_duration = pulse_duration;
                self.pulse_shape = pulse_shape;
                self.t0 = t0;
                self.T = T;
                
                self.applied_phases = [0,0,0];
                self.rabi_scale = [0.5,1,0.5];
                self.duration_scale = [1,1,1];
            end
        end
        
        function self = make_temporal_vectors(self,dt,new_phase)
            if nargin < 3
                new_phase = 0;
            end
            % Determine pulse center times
            self.pulse_center_times = self.t0 + [0,self.T,2*self.T];
            projector_idx = ones(self.number_of_pulses,1);
            
            %Create a temporal vector
            t = 0:dt:(self.pulse_center_times(self.number_of_pulses) + 1e-3);
            t = t(:);
            idx = false(numel(t),1);        %This logical index is used to remove free-propagation times
            self.rabi = zeros(numel(t),1);  %This is the scaling factor for the Rabi frequency
            
            for nn = 1:self.number_of_pulses
                %
                % Loop over number of pulses
                %
                current_pulse_duration = self.duration_scale(nn)*self.pulse_duration;
                if strcmpi(self.pulse_shape,self.SHAPE_SQUARE)
                    %
                    % For SQUARE pulses: limit idx to when the pulse is on
                    % plus a little bit
                    %
                    idx(abs(t - self.pulse_center_times(nn)) <= (current_pulse_duration/2 + 4*dt)) = true;
                    [~,projector_idx(nn)] = min((t - (self.pulse_center_times(nn) + current_pulse_duration/2 + 4*dt)).^2);
                    pulse_envelope = self.square(current_pulse_duration,self.pulse_center_times(nn),t);
                    
                elseif strcmpi(self.pulse_shape,'gaussian')
                    idx(abs(t - self.pulse_center_times(nn)) <= (current_pulse_duration*3 + 4*dt)) = true;
                    [~,projector_idx(nn)] = min((t - (self.pulse_center_times(nn) + current_pulse_duration*3 + 4*dt)).^2);
                    pulse_envelope = sqrt(pi)/(2*self.pi_pulse_duration)*self.gaussian(current_pulse_duration,self.pulse_center_times(nn),t);
                else
                    error('Unknown pulse shape');
                end
                %
                % This appends a phase to the last pulse, as though one is
                % scanning the phase of the intereferometer
                %
                if nn == 3
                    ph = self.applied_phases(nn) + new_phase;
                else
                    ph = self.applied_phases(nn);
                end
                
                self.rabi = self.rabi + exp(1i*ph)*self.rabi_scale(nn)*pulse_envelope;
            end
            self.projector_times = t(projector_idx);
            idx([1,end]) = true;
            idx(projector_idx) = true;
            self.time = t(idx);
            self.rabi = self.rabi(idx);
        end

    end
    
    methods(Static)
        function y = square(w,x0,x)
            y = (abs(x - x0) < w/2);
        end
        
        function y = gaussian(w,x0,x)
            y = exp(-(x - x0).^2/w^2).*(abs(x - x0) < 3*w);
        end
    end
end