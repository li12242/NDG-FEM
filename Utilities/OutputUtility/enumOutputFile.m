%> @brief Enumeration of the output file types (none, NetCDF or VTK).
%> \ingroup Utilities

classdef enumOutputFile < int8
    
    enumeration
        None    (0)
        NetCDF  (1)
        VTK     (2)
    end
    
end

