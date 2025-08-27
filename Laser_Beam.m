classdef Laser_Beam < handle
    properties
        waist           %Intensity e^-2 radius
        power           %Beam power in W
        polarisation    %Polarisation of the laser in spherical basis
        position        %Position of waist in [x,y,z] with z the propagation direction
    end
    
    properties(SetAccess = protected)
        frequency       %Absolute frequency of the beam in Hz
        direction       %Propagation direction, either +1 or -1
        k               %Wavevector of the laser
    end
    
    properties(Access = protected)
        parent
    end
    
    methods
        function self = Laser_Beam(varargin)
            %LASER_BEAM Creates a LASER_BEAM object
            %
            %   self = LASER_BEAM(NAME,VALUE,___) uses name/value pairs to
            %   set parameters.  Unset parameters are given default
            %   parameters
            %
            self.set_defaults;
            self.set(varargin{:});
            
        end
        
        function self = set_parent(self,parent)
            self.parent = parent;
        end
        
        function self = copy(self,obj)
            if ~isa(obj,'Laser_Beam')
                error('Input object must be of type Laser_Beam');
            end
            self.waist = obj.waist;
            self.power = obj.power;
            self.polarisation = obj.polarisation;
            self.position = obj.position;
            self.set_frequency(obj.frequency,obj.direction);
        end
        
        function self = set(self,varargin)
            if mod(numel(varargin),2) ~= 0
                error('Arguments must be in name/value pairs!');
            else
                for nn = 1:2:numel(varargin)
                    v = varargin{nn + 1};
                    switch lower(varargin{nn})
                        case 'waist'
                            self.waist = v;
                        case 'power'
                            self.power = v;
                        case 'position'
                            self.position = v;
                        case 'frequency'
                            self.set_frequency(v);
                        case 'polarisation'
                            self.polarisation = v;
                        case 'direction'
                            self.set_direction(v);
                        otherwise
                            error('Unknown properties ''%s''!',varargin{nn});
                    end
                end
            end
        end
        
        function self = set_defaults(self)
            %SET_DEFAULTS Sets default parameters
            %
            % SELF = SELF.SET_DEFAULTS()
            %
            self.waist = 12.5e-3;
            self.power = 1;
            self.position = [0,0,0];
            self.frequency = 384.230e9;
            self.polarisation = [0,0,1];
            self.direction = 1;
        end
        
        function set_frequency(self,v,direction)
            self.frequency = v;
            if nargin > 2
                self.direction = direction;
            end
            self.k = 2*pi*abs(self.frequency)/const.c*self.direction;
        end
        
        function set_direction(self,direction)
            self.direction = direction;
            self.k = 2*pi*abs(self.frequency)/const.c*self.direction;
        end
        
        function zR = rayleigh_range(self)
            %RAYLEIGH_RANGE Calculates the Rayleigh range of the beam
            %
            %   ZR = SELF.RAYLEIGH_RANGE() returns the Rayleigh range ZR
            %
            zR = abs(self.k)*self.waist^2/2;
        end
        
        function w = calc_waist(self,r,opt)
            zR = self.direction*self.rayleigh_range;
            if nargin > 2 && ~isempty(opt) && ~opt.propagation
                q = -1i*zR;
            elseif self.direction == 1
                q = r(:,3) - self.position(3) - 1i*zR;
            else
                q = self.position(3) - r(:,3) - 1i*zR;
            end
            w = self.waist/self.rayleigh_range*abs(q);
        end
        
        function E = field(self,r,opt)
            I0 = 2*self.power/(pi*self.waist^2);
            E0 = sqrt(I0/(2*const.eps0*const.c));
            zR = self.direction*self.rayleigh_range;
            if nargin > 2 && ~isempty(opt) && ~opt.propagation
                q = -1i*zR;
            elseif self.direction == 1
                q = r(:,3) - self.position(3) - 1i*zR;
            else
                q = self.position(3) - r(:,3) - 1i*zR;
            end
            
            if nargin < 3 || isempty(opt) || (opt.guoy_phase && opt.wavefront)
                E = E0*zR./(1i*q).*exp(1i*self.k*((r(:,1) - self.position(1)).^2 + (r(:,2) - self.position(2)).^2)./(2*q));
            elseif ~opt.guoy_phase && opt.wavefront
                E = E0*zR./(1i*abs(q)).*exp(1i*self.k*((r(:,1) - self.position(1)).^2 + (r(:,2) - self.position(2)).^2)./(2*q));
            elseif ~opt.wavefront && opt.guoy_phase
                E = E0*zR./(1i*q).*exp(real(1i*self.k*((r(:,1) - self.position(1)).^2 + (r(:,2) - self.position(2)).^2)./(2*q)));
            elseif ~opt.wavefront && ~opt.guoy_phase
                E = E0*zR./(1i*abs(q)).*exp(real(1i*self.k*((r(:,1) - self.position(1)).^2 + (r(:,2) - self.position(2)).^2)./(2*q)));
            end
        end
        
        function I = intensity(self,r,opt)
            if nargin < 3
                opt = [];
            end
            I = 2*const.eps0*const.c*abs(self.field(r,opt)).^2;
        end
    end
    
end