%> @brief Assemble the five edge structures of a 3-D mesh union in one call.
%>
%> Every mesh of the union is finished with its side, bottom, halo,
%> bottom halo and surface halo edges (see the detailed comment below).
%>
%> \ingroup NdgMesh
function [ meshes ] = assembleUnion( meshes )
%ASSEMBLEUNION Assemble the edge structures of a 3-D mesh union.
%
% meshes = NdgExtendMesh3d.assembleUnion( {meshA, meshB, ...} )
%
% An extended 3-D mesh carries five edge structures -- the inner
% (side) edge, the bottom inner edge, the halo boundary edge, the
% bottom halo edge and the surface halo edge -- and every benchmark
% used to spell out the five constructions on its own. This factory
% finishes every mesh of the union in one call.
%
% The vertex space of the union is inherited from the 2-D meshes:
% when the 2-D layer comes from NdgMesh2d.assembleUnion, the
% renumbering carries over to the 3-D extension.
%
% meshes is a cell array of NdgExtendMesh3d, one entry per mesh.

% ======================================================================
%> This function is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
% ======================================================================

narginchk( 1, 1 );
if ( ~iscell( meshes ) )
    error( 'NdgExtendMesh3d:NotACellArray', ...
        'The meshes must be given as a cell array, one mesh per entry.' );
end
Nmesh = numel( meshes );
for m = 1:Nmesh
    if ( ~isa( meshes{m}, 'NdgExtendMesh3d' ) )
        error( 'NdgExtendMesh3d:NotAnExtendMesh3d', ...
            'Entry %d of the mesh list is a %s, not an NdgExtendMesh3d.', ...
            m, class( meshes{m} ) );
    end
end
meshes = [meshes{:}];

%> finish every mesh with its five edge structures
for m = 1:Nmesh
    meshes(m).InnerEdge = NdgSideEdge3d( meshes, m );
    meshes(m).BottomEdge = NdgBottomInnerEdge3d( meshes, m );
    meshes(m).BoundaryEdge = NdgHaloEdge3d( meshes, m );
    meshes(m).BottomBoundaryEdge = NdgBottomHaloEdge3d( meshes, m );
    meshes(m).SurfaceBoundaryEdge = NdgSurfaceHaloEdge3d( meshes, m );
end
end% func
