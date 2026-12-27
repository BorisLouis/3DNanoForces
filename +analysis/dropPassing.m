function events = dropPassing(events,slides,p)
%DROPPASSING removes short stops of particles that slide along a line
%   A sliding particle now and then stops for a moment, also at a trap. An
%   event shorter than p.slideStop is removed if particles slide past that
%   trap in the same movie. They must be seen on both sides of the trap, so a
%   particle that slides towards a trap and stays there is not removed.
    passed = false(height(events),1);
    for i = find(events.tEnd-events.tStart < p.slideStop)'
        e    = events(i,:);
        past = abs(slides.y-e.y) <= p.arrayRadius(2) & ...
            slides.xMin <= e.x-p.arrayRadius(1) & slides.xMax >= e.x+p.arrayRadius(1);
        passed(i) = any(past & slides.movie == e.movie);
    end
    events = events(~passed,:);
end
