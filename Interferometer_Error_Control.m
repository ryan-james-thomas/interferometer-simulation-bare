classdef Interferometer_Error_Control < handle
    properties
        pulse_area
        stark_shift
        guoy_phase
        wavefront
        propagation
    end
    
    methods
        function self = Interferometer_Error_Control
            self.pulse_area = true;
            self.stark_shift = true;
            self.guoy_phase = true;
            self.wavefront = true;
            self.propagation = true;
        end
    end
end