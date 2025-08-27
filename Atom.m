classdef Atom < handle
    properties
        species     %Species of atom
        mass        %Mass of the atom
        
        position
        velocity
        
        delayed_path
        advanced_path
        
        upper_parasitic_path
        lower_parasitic_path
    end
    
    properties(Constant)
        SPECIES_RB87 = 'Rb87';
    end
    
    methods
        function self = Atom(species)
            %ATOM Creates an ATOM object
            if nargin == 0
                self.species = Atom.SPECIES_RB87;
                self.mass = const.mRb;
            else
                switch lower(species)
                    case lower(Atom.SPECIES_RB87)
                        self.species = Atom.SPECIES_RB87;
                        self.mass = const.mRb;
                    otherwise
                        error('Atom type ''%s'' unsupported!',species);
                end
            end
            self.reset_state;
        end
        
        function self = reset_state(self)
            for nn = 1:numel(self)
                self(nn).delayed_path = [1;0];
                self(nn).advanced_path = [1;0];
                self(nn).upper_parasitic_path = [0;0];
                self(nn).lower_parasitic_path = [0;0];
            end
        end
        
        function self = set_motional_state(self,r,v)
            for nn = 1:numel(self)
                self(nn).position = r(nn,:);
                self(nn).velocity = v(nn,:);
            end
        end
        
        function self = initialize_distribution(self,initial_size,initial_temperature)
            if nargin < 2
                initial_size = [0,0,0];
                initial_temperature = [0,0,0];
            elseif nargin < 3
                initial_temperature = [0,0,0];
            end
            
            for nn = 1:numel(self)
                self(nn,1).position = initial_size(:)'.*randn(1,3);
                self(nn,1).velocity = sqrt(const.kb*initial_temperature(:)'/self(nn).mass).*randn(1,3);
            end
        end
        
        function [P,Pupper,Plower,S] = calculate_mean_populations(self)
            [S,Supper,Slower] = deal(zeros(2,numel(self)));
            for nn = 1:numel(self)
                S(:,nn) = abs(self(nn).delayed_path + self(nn).advanced_path).^2;
                Supper(:,nn) = abs(self(nn).upper_parasitic_path).^2;
                Slower(:,nn) = abs(self(nn).lower_parasitic_path).^2;
            end
            P = mean(S,2);
            Pupper = mean(Supper,2);
            Plower = mean(Slower,2);
        end
         
    end
    
    methods(Static)
        function atoms = initialize_sample(species,number_of_atoms,varargin)            
            atoms = Atom.empty;
            for nn = 1:number_of_atoms
                atoms(nn,1) = Atom(species);
            end
            atoms.initialize_distribution(varargin{:});
        end
    end
    
end