classdef Interferometer_Pulse < handle
    properties
        %
        % Input values
        %
        duration        %Pulse duration
        shape           %Pulse shape
        center_time     %Times at which the center of each pulse occurs        
        phase           %Phase of the pulse    
        %
        % Output values
        %
        time
        rabi
    end
    
    properties(Constant)
        SHAPE_SQUARE = 'square';
        SHAPE_GAUSSIAN = 'gaussian';
    end
    
    methods
        function self = Interferometer_Pulse(pulse_shape,duration,center_time,ph)
            self.set_defaults;
            if nargin > 0
                self.shape = pulse_shape;
                self.duration = duration;
                self.center_time = center_time;
                self.phase = ph;         
            end
        end
        
        function self = set_defaults(self)
            self.shape = Interferometer_Pulse.SHAPE_SQUARE;
            self.duration = 5e-6;
            self.center_time = 0;
            self.phase = 0;
        end
        
        function self = set(self,varargin)
            if numel(self) > 1
                for nn = 1:numel(self)
                    self(nn).set(varargin{:});
                end
            else
                if mod(numel(varargin),2) ~= 0
                    error('Arguments must appear in name/value pairs!');
                end
                for nn = 1:2:numel(varargin)
                    v = varargin{nn + 1};
                    switch lower(varargin{nn})
                        case 'center_time'
                            self.center_time = v;
                        case {'phase'}
                            self.phase = v;
                        case 'shape'
                            self.shape = v;
                        case 'duration'
                            self.duration = v;
                        otherwise
                            error('Unsupported option ''%s''',varargin{nn});
                    end
                end
            end
        end
        
        function [t,r] = make_temporal_vectors(self,dt)
            if strcmpi(self.shape,self.SHAPE_SQUARE)
                self.time = self.center_time + ((-self.duration/2 - 4*dt):dt:(self.duration/2 + 4*dt));
                self.rabi = Interferometer_Pulse.square(self.duration,self.center_time,self.time(:));
            elseif strcmpi(self.shape,self.SHAPE_GAUSSIAN)
                self.time = self.center_time + ((-3*self.duration - 4*dt):dt:(3*self.duration + 4*dt));
                self.rabi = exp(1i*self.phase).*Interferometer_Pulse.gaussian(self.duration,self.center_time,self.time(:));
            end
            self.time = self.time(:);
            t = self.time;
            r = self.rabi;
        end
        
        function ph = get_phases(self)
            ph = zeros(numel(self),1);
            for nn = 1:numel(self)
                ph(nn) = self(nn).phase;
            end
        end

    end
    
    methods(Static)
        function y = square(w,x0,x)
%             y = 1*(abs(x - x0) < w/2);
            y = 1*((x >= (x0 - w/2)) & (x < (x0 + w/2)));
        end
        
        function y = gaussian(w,x0,x)
            y = exp(-(x - x0).^2/w^2).*(abs(x - x0) < 3*w);
        end
    end
end