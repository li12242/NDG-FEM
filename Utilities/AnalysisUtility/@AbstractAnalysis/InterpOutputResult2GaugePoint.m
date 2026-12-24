%> @brief Interpolate one output step of the results onto the gauge points.
%>
%> The field is read from the output file of each mesh and evaluated
%> with the pre-computed interpolation matrices.
%> \ingroup PostProcess

function [ data ] = InterpOutputResult2GaugePoint( obj, step )
%INTERPOUTPUTRESULT2GAUGEPOINT Interpolate an output step onto the gauge points
%   Detailed explanation goes here

Nstep = obj.phys.outputFile(1).outputStep;
if( step > Nstep )
    error( 'Output step num is out of range.' );
end

data = zeros( obj.Ng, obj.phys.Nvar );
for m = 1 : obj.Nmesh
    if( obj.NgaugePerMesh(m) > 0 )
        gid = obj.gaugeIdPerMesh( 1:obj.gaugeIdPerMesh(obj.NgaugePerMesh(m)) );
        field = obj.phys.outputFile( m ).readOutputResult( step );
        
        for n = 1:obj.NgaugePerMesh(m)
            id = gid(n);
            cellId = obj.gaugeCell(id);
            Vg = obj.Vg{id};
            
            for fld = 1:obj.phys.Nvar
                data(id, fld) = Vg * field(:, cellId, fld);
            end
        end
    end
end


end
