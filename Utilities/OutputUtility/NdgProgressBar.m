function h = NdgProgressBar( title )
%NDGPROGRESSBAR Create a wait bar for the temporal integration loops.
%
%   h = NdgProgressBar( title ) returns a handle that can be passed to
%   NdgProgressBar( ratio, h, message ) (waitbar-compatible), or [] when
%   no interactive desktop is available.
%
%   Creating the first waitbar in a MATLAB session costs several
%   seconds (it loads the Java/UI framework), which dominates short
%   headless or batch runs. In those sessions the progress bar is
%   invisible anyway, so a no-op handle is returned and the integration
%   loop skips the per-step updates. In interactive sessions the
%   returned handle is a regular waitbar.

if usejava('desktop')
    h = waitbar( 0, title );
else
    h = [];
end
end
