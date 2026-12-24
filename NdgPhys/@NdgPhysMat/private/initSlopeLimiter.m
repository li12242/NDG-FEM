%> @brief Create the slope limiter from the options.
%> 
%> Builds the limiter requested by the "limiterType" option for the
%> mesh dimension of the solver (1-D: None, TVB, BJ; 2-D: None, Vert,
%> BJ; 3-D: None), and returns the non-limiter by default.
%> \ingroup NdgPhys
function [ limiter ] = initSlopeLimiter( physMat )
%INITSLOPELIMITER Create the slope limiter from the options
%
%   limiter = initSlopeLimiter( physMat ) builds the slope limiter
%   requested by the 'limiterType' option for the mesh dimension of
%   the solver:
%
%     1-D: None, TVB (needs the 'limiterParameter' option), BJ
%     2-D: None, Vert, BJ
%     3-D: None
%
%   Combinations without an implementation (e.g. the vertex-based
%   limiter on 1-D/3-D meshes or the TVB limiter on 2-D/3-D meshes)
%   raise a descriptive error instead of an "undefined class"
%   failure. Without the 'limiterType' option the non-limiter is
%   returned.

if physMat.option.isKey('limiterType')
    type = physMat.getOption('limiterType');
    dim = physMat.meshUnion(1).type;
    if dim == enumMeshDim.One
        [ limiter ] = initSlopeLimiter1d( physMat.meshUnion, type, physMat );
    elseif dim == enumMeshDim.Two
        [ limiter ] = initSlopeLimiter2d( physMat.meshUnion, type );
    elseif dim == enumMeshDim.Three
        [ limiter ] = initSlopeLimiter3d( physMat.meshUnion, type );
    else
        error( 'NdgPhysMat:initSlopeLimiter:UnknownMeshDimension', ...
            'Unknown mesh dimension %d.', double(dim) );
    end
else % default non limiter
    limiter = NdgNonLimiter( physMat.meshUnion );
end

end

function [ limiter ] = initSlopeLimiter3d( mesh, type )
% 3-D meshes: only the non-limiter is implemented so far
if ( type == enumLimiter.None )
    limiter = NdgNonLimiter( mesh );
else
    error( 'NdgPhysMat:initSlopeLimiter:UnsupportedLimiter3d', ...
        ['Only the None limiter type is implemented for 3-D meshes; ' ...
        'requested type %d.'], double(type) );
end
end

function [ limiter ] = initSlopeLimiter1d( mesh, type, solver )
if ( type == enumLimiter.None )
    limiter = NdgNonLimiter( mesh );
elseif( type == enumLimiter.TVB )
    if ~solver.option.isKey('limiterParameter')
        error( 'NdgPhysMat:initSlopeLimiter:MissingLimiterParameter', ...
            ['The TVB limiter on 1-D meshes requires the ' ...
            '''limiterParameter'' option.']);
    end
    limiter = NdgTVB1d( mesh, solver.getOption('limiterParameter') );
elseif( type == enumLimiter.BJ )
    limiter = NdgBJ1d( mesh );
else
    error( 'NdgPhysMat:initSlopeLimiter:UnsupportedLimiter1d', ...
        ['The limiter type %d is not implemented for 1-D meshes; ' ...
        'supported types are None, TVB and BJ.'], double(type) );
end
end

function [ limiter ] = initSlopeLimiter2d( mesh, type )
if ( type == enumLimiter.None )
    limiter = NdgNonLimiter( mesh );
elseif ( type == enumLimiter.Vert )
    limiter = NdgVertLimiter2d( mesh );
elseif ( type == enumLimiter.BJ )
    limiter = NdgBJ2d( mesh );
else
    error( 'NdgPhysMat:initSlopeLimiter:UnsupportedLimiter2d', ...
        ['The limiter type %d is not implemented for 2-D meshes; ' ...
        'supported types are None, Vert and BJ.'], double(type) );
end
end
