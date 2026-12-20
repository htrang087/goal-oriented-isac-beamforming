function relayout(h)
%RELAYOUT Force MATLAB to recompute legend and label sizes after a font change.
drawnow; f=[tempname '.pdf']; exportgraphics(h,f,'ContentType','vector'); delete(f); drawnow;
end
