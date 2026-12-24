%> @brief Enumeration of the output interval types (by time or by step).
%> \ingroup Utilities

classdef enumOutputInterval < int8

    enumeration
        DeltaTime (1)
        DeltaStep (2)
    end
end

