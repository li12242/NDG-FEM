%> @brief Assemble the edge structures of a 2-D mesh union in one call.
%>
%> The vertices of the meshes are renumbered into one global numbering
%> ('disjoint' mode) or checked for consistency with a shared numbering
%> ('shared' mode), then every mesh is finished with ConnectMeshUnion and
%> its InnerEdge and BoundaryEdge (see the detailed comment below).
%>
%> \ingroup NdgMesh
function [ meshes ] = assembleUnion( meshes, BCToV, mode )
%ASSEMBLEUNION Assemble the edge structures of a mesh union in one call.
%
% meshes = NdgMesh2d.assembleUnion( {meshA, meshB, ...}, BCToV )
% meshes = NdgMesh2d.assembleUnion( ..., BCToV, 'shared' )
%
% A union of several meshes carries one global vertex numbering, and
% its faces connect across two meshes only when they share the
% global vertex pairs. Assembling a union by hand is a four-step
% ceremony that every caller used to spell out on its own -- the
% vertex renumbering, the ConnectMeshUnion sweep, the InnerEdge and
% the BoundaryEdge of every mesh -- and two of the recent
% multi-mesh bugs (wrong connection inheritance, vertex-space
% sizing) hid exactly in this boilerplate. This factory carries the
% ceremony once:
%
%  1. 'disjoint' mode (default): renumber the vertices of every
%     mesh sequentially, so the meshes occupy disjoint global
%     vertex ranges and never connect to each other (a federation
%     of independent grids, e.g. for the multi-mesh limiters);
%  2. 'shared' mode: the meshes already share one global vertex
%     numbering (identical Nv, vx and vy, as produced by a single
%     Gmsh file); the consistency of the vertex coordinates is
%     checked, not renumbered;
%  3. finish every mesh with ConnectMeshUnion and build its
%     InnerEdge and BoundaryEdge.
%
% BCToV are the boundary vertex pairs, 3 x Nb (the two vertex
% indices and the boundary condition type). In the disjoint mode a
% cell array with the LOCAL pairs of every mesh, renumbered along
% with the meshes; in the shared mode a single global array.

% ======================================================================
%> This function is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
% ======================================================================

narginchk( 2, 3 );
if ( nargin < 3 )
    mode = 'disjoint';
end
if ( ~any( strcmpi( mode, {'disjoint', 'shared'} ) ) )
    error( 'NdgMesh2d:UnknownUnionMode', ...
        ['The union mode must be ''disjoint'' or ''shared'', ', ...
        'not ''%s''.'], mode );
end
if ( ~iscell( meshes ) )
    error( 'NdgMesh2d:NotACellArray', ...
        'The meshes must be given as a cell array, one mesh per entry.' );
end
Nmesh = numel( meshes );
for m = 1:Nmesh
    if ( ~isa( meshes{m}, 'NdgMesh2d' ) )
        error( 'NdgMesh2d:NotAMesh2d', ...
            'Entry %d of the mesh list is a %s, not an NdgMesh2d.', ...
            m, class( meshes{m} ) );
    end
end

if ( strcmpi( mode, 'disjoint' ) )
    if ( ~iscell( BCToV ) )
        error( 'NdgMesh2d:WrongBCToVLayout', ...
            ['The disjoint mode needs the boundary vertex pairs of ', ...
            'every mesh as a cell array of local (3 x Nb) arrays.'] );
    end
    if ( numel( BCToV ) ~= Nmesh )
        error( 'NdgMesh2d:WrongBCToVLayout', ...
            'One boundary-pair array per mesh is required (%d given).', ...
            numel( BCToV ) );
    end
    %> renumber every mesh into a disjoint global vertex range
    %> over the stacked coordinates of all the meshes
    vx = []; vy = [];
    offsetTotal = 0;
    for m = 1:Nmesh
        vx = [vx; meshes{m}.vx];  %#ok<AGROW>
        vy = [vy; meshes{m}.vy];  %#ok<AGROW>
        offsetTotal = offsetTotal + meshes{m}.Nv;
    end
    renumbered = cell( 1, Nmesh );
    bc = zeros( 3, 0 );
    offset = 0;
    for m = 1:Nmesh
        part = meshes{m};
        renumbered{m} = NdgMesh2d( part.cell, offsetTotal, vx, vy, ...
            part.K, part.EToV + offset, part.EToR );
        bc = [bc, [BCToV{m}(1:2, :) + offset; ...  %#ok<AGROW>
            BCToV{m}(3, :)]];
        offset = offset + part.Nv;
    end
    meshes = [renumbered{:}];
    BCToV = bc;
else
    %> the meshes share one global numbering: identical vertex space
    for m = 2:Nmesh
        if ( meshes{m}.Nv ~= meshes{1}.Nv )
            error( 'NdgMesh2d:InconsistentVertexSpace', ...
                ['Mesh %d has %d vertices, but mesh 1 has %d; the ', ...
                'shared mode needs one global vertex numbering ', ...
                '(identical Nv, vx and vy).'], m, meshes{m}.Nv, ...
                meshes{1}.Nv );
        end
        if ( ~isequal( meshes{m}.vx, meshes{1}.vx ) || ...
                ~isequal( meshes{m}.vy, meshes{1}.vy ) )
            error( 'NdgMesh2d:InconsistentVertexSpace', ...
                ['Mesh %d stores different coordinates for the same ', ...
                'global vertex numbers as mesh 1; a shared global ', ...
                'numbering must map every vertex number to one ', ...
                'point.'], m );
        end
    end
    meshes = [meshes{:}];
end

%> finish every mesh: assemble the connections and the edges
for m = 1:Nmesh
    meshes(m).ConnectMeshUnion( m, meshes );
    meshes(m).InnerEdge = NdgInnerEdge2d( meshes, meshes(m).ind );
    meshes(m).BoundaryEdge = NdgHaloEdge2d( meshes, meshes(m).ind, ...
        BCToV );
end
end% func
