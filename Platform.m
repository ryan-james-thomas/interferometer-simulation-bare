classdef Platform < handle
    properties
        acceleration_dc
        acceleration_ac_amplitudes
        acceleration_ac_frequencies
        acceleration_ac_phases
    end
    
    properties(Access = protected)
        parent
    end
    
    methods
        function self = Platform(a_dc)
            if nargin == 0
                self.acceleration_dc = [0,0,0];
            else
                self.acceleration_dc = a_dc;
            end
%             self.motion = @(x) Platform.dc_motion(x,[0,0,0]);
        end
        
        function [r,v] = motion(self,t)
            % DC motion
            r_dc = 0.5*repmat(self.acceleration_dc,numel(t),1).*repmat(t.^2,1,3);
            v_dc = repmat(self.acceleration_dc,numel(t),1).*repmat(t,1,3);
            if isempty(self.acceleration_ac_amplitudes)
                r = r_dc;
                v = v_dc;
            else
                r_ac = zeros(numel(t),3);
                v_ac = zeros(numel(t),3);
                for col = 1:size(r_ac,2)
                    for row = 1:size(self.acceleration_ac_amplitudes,1)
                        if self.acceleration_ac_amplitudes(row,col) == 0
                            continue
                        end
                        v_ac(:,col) = v_ac(row,col) - self.acceleration_ac_amplitudes(row,col)./(2*pi*self.acceleration_ac_frequencies(row,col)).*(cos(2*pi*self.acceleration_ac_frequencies(row,col)*t...
                            + self.acceleration_ac_phases(row,col)) - cos(self.acceleration_ac_phases(row,col)));
                        r_ac(:,col) = r_ac(row,col) - self.acceleration_ac_amplitudes(row,col).*(1./(2*pi*self.acceleration_ac_frequencies(row,col)).^2.*(sin(2*pi*self.acceleration_ac_frequencies(row,col)*t...
                            + self.acceleration_ac_phases(row,col)) - sin(self.acceleration_ac_phases(row,col))) - 1./(2*pi*self.acceleration_ac_frequencies(row,col)).*t.*cos(self.acceleration_ac_phases(row,col)));
                    end
                end
                r = r_dc + r_ac;
                v = v_dc + v_ac;
            end
        end
        
        function a = acceleration(self,t)
            t = t(:);
            a = zeros(numel(t),3);
            for col = 1:size(a,2)
                for row = 1:size(self.acceleration_ac_amplitudes,1)
                    if self.acceleration_ac_amplitudes(row,col) == 0
                        continue
                    end
                    a(:,col) = a(:,col) + self.acceleration_ac_amplitudes(row,col)*sin(2*pi*self.acceleration_ac_frequencies(row,col)*t + self.acceleration_ac_phases(row,col));
                end
            end
            a = a + self.acceleration_dc;
        end
        
        function [r,v] = dc_motion(self,t)
            r = 0.5*repmat(self.acceleration_dc,numel(t),1).*repmat(t.^2,1,3);
            v = repmat(self.acceleration_dc,numel(t),1).*repmat(t,1,3);
        end
        
        function self = set_parent(self,parent)
            self.parent = parent;
        end
    end
    
    methods(Static)
%         function [r,v] = dc_motion(t,a)
%             r = 0.5*[a(1)*t.^2,a(2)*t.^2,a(3)*t.^2];
%             v = [a(1)*t,a(2)*t,a(3)*t];
%         end

        function x = psd(t,func)
            dt = t(2) - t(1);
            N = numel(t);
            x = randn(N,1);
            y = fftshift(fft(x));
            f = 1/(2*dt)*linspace(-1,1,N)';
            z = func(f);
            z(isnan(z) | isinf(z)) = 0;
            x = real(ifft(ifftshift((z.*y))));
        end
    end
    
end