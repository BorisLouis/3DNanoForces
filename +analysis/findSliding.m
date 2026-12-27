function slides = findSliding(tracks,p)
%FINDSLIDING finds particles that are held on a line but move along it
%   They stay near the interface and within p.confineRadius in one direction,
%   and travel at least p.slideMin along the line.
%   slides : table like the one of analysis.findTrapEvents, with the range
%            in x (xMin, xMax) and the distance travelled (nm, largest range)
    p.trapCriterion = 'line';
    slides = analysis.findTrapEvents(tracks,[],p);
    limit  = @(f,v) arrayfun(@(a,b) f(v(a:b)),slides.firstRow,slides.lastRow);
    slides.xMin     = limit(@min,tracks.x); slides.xMax = limit(@max,tracks.x);
    slides.distance = hypot(slides.xMax-slides.xMin,limit(@range,tracks.y));
    slides = slides(slides.distance >= p.slideMin,:);
end
