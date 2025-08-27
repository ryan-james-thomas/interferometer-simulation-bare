classdef Atomic_Sample < handle
    properties
        number_of_atoms
        
        disable_initialization
        initialization_function
        initial_size
        initial_temperature
        initial_position
        initial_velocity
    end
    
    properties(SetAccess = protected)
        atoms
        r
        v
    end
    
    properties(Access = protected)
        parent
    end
    
    methods
        function self = Atomic_Sample(number_of_atoms)
            self.number_of_atoms = number_of_atoms;
            self.atoms = Atom.initialize_sample(Atom.SPECIES_RB87,number_of_atoms);
            
            self.disable_initialization = 0;
            self.initial_size = [0,0,0];
            self.initial_temperature = [0,0,0];
            self.initial_position = [0,0,0];
            self.initial_velocity = [0,0,0];
            self.initialization_function = [];
        end
        
        function self = set_parent(self,parent)
            self.parent = parent;
        end
        
        function self = initialize(self,initial_size,init_temperature)
            if nargin >= 2
                self.initial_size = initial_size(:)';
            end
            
            if nargin >= 3
                self.initial_temperature = init_temperature(:)';
            end
            
            if ~self.disable_initialization
                self.r = self.initial_position + self.initial_size.*randn(self.number_of_atoms,3);
                self.v = self.initial_velocity + sqrt(const.kb*self.initial_temperature/self.atoms(1).mass).*randn(self.number_of_atoms,3);
            end

            if ~isempty(self.initialization_function)
                [self.r,self.v] = self.initialization_function(self.r,self.v);
            end
            
            self.atoms.reset_state;
            self.atoms.set_motional_state(self.r,self.v);
        end
        
        function r = get_motion(self,t)
            if nargin < 2
                t = 0;
            end
            r = zeros(self.number_of_atoms,3);
            for nn = 1:self.number_of_atoms
                r(nn,:) = self.atoms(nn).position + self.atoms(nn).velocity*t;
            end
        end
        
    end
    
    
    
end