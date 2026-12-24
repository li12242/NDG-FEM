%> @brief Build an NdgPostProcess object for a finished solver run.
%>
%> The mesh union and the output case name of the physical solver are
%> wrapped so that the recorded NetCDF results can be analysed and
%> visualized. The solver must have run with the option
%> 'outputCaseName' set.
%> \ingroup PostProcess

function [ physPost ] = makeNdgPostProcessFromNdgPhys( phys )
%MAKE NDGPOSTPROCESSFROMNDGPHYS Build an NdgPostProcess for a solver run.
%   physPost = makeNdgPostProcessFromNdgPhys( phys ) wraps the mesh union
%   and the output case name of the physical solver `phys`, so the recorded
%   NetCDF results can be analysed and visualised, e.g.
%
%       pos = makeNdgPostProcessFromNdgPhys( adv );
%       pos.drawResult( 1, 1, 0 );
%
%   The solver must have run with the option 'outputCaseName' set.
%
%   See also: NdgPostProcess.

if ( ~phys.option.isKey('outputCaseName') )
    error( 'NdgPostProcess:NoCaseName', ...
        ['Please set the output case name option "outputCaseName" ', ...
         'before creating the post-processor.'] );
end
physPost = NdgPostProcess( phys.meshUnion, phys.getOption('outputCaseName') );
end
