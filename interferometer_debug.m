classdef interferometer_debug < handle
    properties
        Pdelayed
        Padvanced
        r
        v
    end
    
    methods
        function self = interferometer_debug(Nt)
            if nargin > 0
                self.initialize(Nt);
            end
        end
        
        function self = initialize(Nt,Natoms)
            [self.Pdelayed,self.Padvanced] = deal(zeros(2,Nt));
            self.r = zeros(Natoms,3,Nt);
            self.v = zeros(Natoms,3,Nt);
        end
    end
    
end