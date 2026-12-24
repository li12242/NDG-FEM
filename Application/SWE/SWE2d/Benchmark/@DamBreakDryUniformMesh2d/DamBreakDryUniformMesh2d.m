%> @brief Dry-bed dam-break benchmark on the rotating uniform mesh.
%
%> The dry-bed variant of the rotating-channel dam break: the bed
%> downstream of the dam is dry (h1 = 0) and the wet/dry front
%> travels at 2*sqrt(gra*h0). It uses three cross-channel sections
%> and the HLL flux, and the wet/dry status of the initial field is
%> evaluated once after the construction. See DamBreakUniformMesh2d
%> for the shared skeleton and getExactDamBreak1d for the exact
%> solution.
%
% ======================================================================
%> This class is part of the NDGOM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
% ======================================================================
classdef DamBreakDryUniformMesh2d < DamBreakUniformMesh2d

    properties ( Constant )
        %> wet/dry depth threshold
        hmin = 1e-5
    end

    methods
        function obj = DamBreakDryUniformMesh2d( N, M, cellType, theta )
            %> three cross-channel sections and the HLL flux
            obj = obj@DamBreakUniformMesh2d( N, M, cellType, theta, ...
                3, enumSWENumFlux.HLL );
            %> evaluate the wet/dry status of the initial field
            obj.fphys = obj.matEvaluatePostFunc( obj.fphys );
        end
    end
end
