function [traps,bits] = trapSequences(traps,data,p)
%TRAPSEQUENCES particles that are stored together in each trap, such as 1-1-2
%   Particles in one trap are too close to be tracked separately, but every
%   extra particle adds its intensity to the spot. An arrival is therefore
%   the moment a color appears in a trap, or a lasting step up of its
%   intensity. Both must be at least p.bitStep times the intensity of a
%   free particle of that color.
%   A particle has left when it is not seen for p.bitGap. Time in which
%   another moving particle is close enough to hide it does not count, but
%   after p.bitHidden it has always left.
%   An immobile particle that was there from the start is not a bit.
%   traps : gets the columns
%       sequence : the largest number of particles that were in the trap at
%                  the same time (for at least p.bitOverlap), as colors in
%                  order of arrival. Colors that arrive together (within
%                  p.bitTogether) are written 1+2
%       nBits    : number of particles in this sequence
%       history  : content of the trap in time, for example 1 > 1-2 > 2
%       arrivals : all arrivals, also of particles that did not overlap
%       kept     : true if no particle left before the field was switched off
%   bits  : table with one row per change
%       row (in traps), color, time, change (1 arrival, -1 loss), number (of
%       particles of this color after it), level (intensity after it),
%       seen (true if a particle was tracked into the trap, or out of it for
%       a loss, at that time), onto (color of the last particle that was
%       still in the trap, 0 if it was empty)
    bits = table('Size',[0 7],'VariableTypes',[repmat({'double'},1,6) {'logical'}],...
        'VariableNames',{'row','color','time','change','number','level','seen'});
    single = arrayfun(@(d) freeIntensity(d.tracks,p),data);
    dt     = data(1).info.frameTime;
    for i = 1:height(traps)
        found = cell(1,2); stuck = false(1,2);
        for c = 1:2
            sites    = data(c).info.immobileSites;
            stuck(c) = any(sites.movie == traps.movie(i) & hypot(sites.x-traps.x(i),sites.y-traps.y(i)) <= p.trapRadius);
            [S,masked] = multicolor.trapSignal(data,traps(i,:),c,p);
            found{c} = findSteps(S,masked,single(c),stuck(c),dt,p);
        end
        found{1} = removeLeakSteps(found{1},found{2},p.ghostFactor*data(1).info.ghosts.leak,p.bitMinFrames*dt);
        for c = 1:2
            steps = found{c}; number = 0; missing = 0;
            for k = 1:size(steps,1)
                before = number;
                if steps(k,2) < 0 && number == 0, missing = missing+1; continue, end %of the immobile particle
                if steps(k,2) > 0 && missing > 0, missing = missing-1; continue, end
                number = max(number+steps(k,2),steps(k,3) > 0 & ~stuck(c));
                if steps(k,3) == 0, number = 0; end
                if number == before, continue, end        %dimmer, but still one particle
                seen   = crossed(data(c).tracks,traps(i,:),steps(k,1),steps(k,2),p);
                bits(end+1,:) = {i,c,steps(k,1),steps(k,2),number,steps(k,3),seen}; %#ok<AGROW>
            end
        end
    end
    bits = sortrows(bits,{'row','time'});
    traps.sequence = strings(height(traps),1);
    traps.nBits    = zeros(height(traps),1);
    traps.history  = strings(height(traps),1);
    bits.onto      = zeros(height(bits),1);
    traps.arrivals = zeros(height(traps),1);
    traps.kept     = false(height(traps),1);
    for i = 1:height(traps)
        b = bits(bits.row == i,:);
        [traps.sequence(i),traps.nBits(i),traps.history(i),bits.onto(bits.row == i)] = stored(b,p);
        traps.arrivals(i) = sum(b.change > 0);
        traps.kept(i)     = any(b.change > 0) && all(b.change > 0);
    end
end

function [sequence,n,history,onto] = stored(b,p)
    %content of the trap after every change. When one of several particles of
    %the same color leaves, it is not known which one: the last one is taken out
    content = zeros(0,2);                                  %color and arrival time
    onto    = zeros(height(b),1); names = strings(1,0); score = zeros(0,2);
    until   = [b.time(2:end); p.fieldOff];
    for k = 1:height(b)
        if b.change(k) > 0
            if ~isempty(content), onto(k) = content(end,1); end
            content(end+1,:) = [b.color(k) b.time(k)]; %#ok<AGROW>
        else
            own = find(content(:,1) == b.color(k));
            content(own(b.number(k)+1:end),:) = [];
        end
        if isempty(content) || until(k)-b.time(k) < p.bitOverlap, continue, end
        name = string(content(1,1));
        for j = 2:size(content,1)
            sign = '-';
            if content(j,1) ~= content(j-1,1) && content(j,2)-content(j-1,2) <= p.bitTogether, sign = '+'; end
            name = name+sign+content(j,1);
        end
        names(end+1) = name; score(end+1,:) = [size(content,1) numel(unique(content(:,1)))]; %#ok<AGROW>
    end
    [sequence,n,history] = deal("",0,strjoin(names,' > '));
    if isempty(names)                                      %only short visits
        first = find(b.change > 0,1); if isempty(first), return, end
        [sequence,n,history] = deal(string(b.color(first)),1,string(b.color(first))); return
    end
    [~,o] = sortrows(score,'descend'); sequence = names(o(1)); n = score(o(1),1);
end

function single = freeIntensity(T,p)
    %typical intensity of one particle, away from the interface
    T       = analysis.selectTraces(T(T.z < -p.trapHeight & ~isnan(T.intensity),:),p.traceMinFrames);
    [~,~,n] = analysis.traceLimits(T.trace);
    single  = median(accumarray(n,T.intensity,[],@median));
end

function steps = findSteps(S,masked,single,stuck,dt,p)
    %[time, change, level] of the appearance, the intensity steps and the loss
    steps = zeros(0,3);
    S     = S(S.time >= p.fieldOn & S.time <= p.fieldOff,:);
    if height(S) < p.bitMinFrames, return, end
    %time without the particle, not counting time in which it can be hidden
    hidden = @(from,to) sum(masked > from & masked < to)*dt;
    after  = [S.time(2:end); p.fieldOff];
    gap    = after-S.time-dt;
    left   = gap > p.bitHidden | gap-arrayfun(hidden,S.time,after) > p.bitGap;
    if stuck, left(:) = false; end                      %the immobile particle does not leave
    stay   = cumsum([1; left(1:end-1)]);
    for s = find(accumarray(stay,1) >= p.bitMinFrames)'
        now = stay == s; t = S.time(now); x = S.intensity(now); weak = S.leak(now);
        ok = ~isnan(x);
        if ~any(ok), x(:) = single*~any(weak);             %seen, but no intensity measured
        elseif sum(ok) < p.bitMinFrames, x(:) = median(x(ok)); %too few to find steps
        else                                               %steps from measured intensities only
            limits = t([1 end]); t = t(ok); x = x(ok); weak = weak(ok); t([1 end]) = limits;
        end
        v     = movmedian(x,5);
        edges = split(v,1,numel(v),single,p);
        level = arrayfun(@(a,b) median(v(a:b)),edges(1:end-1),edges(2:end)-1);
        limit = arrayfun(@(a,b) median(weak(a:b)),edges(1:end-1),edges(2:end)-1);
        for k = 1:numel(level)
            if level(k) >= max(p.bitStep*single,limit(k)), continue, end
            %nothing there or only a leak, unless a particle that was there
            %is too weak to be seen next to the leak
            if k > 1 && level(k-1) > 0 && level(k-1) < limit(k), level(k) = level(k-1); else, level(k) = 0; end
        end
        level = [0; level; 0]; time = [t(edges(1:end-1)); t(end)]; %#ok<AGROW>
        if ~left(find(now,1,'last')), level(end) = level(end-1); end
        for k = 2:numel(level)
            if level(k) ~= level(k-1)
                if level(k) > level(k-1)                   %first moment it is really there
                    part = edges(k-1):edges(k)-1;
                    time(k-1) = t(part(find(v(part) >= mean(level(k-1:k)),1)));
                end
                steps(end+1,:) = [time(k-1) sign(level(k)-level(k-1)) level(k)]; %#ok<AGROW>
            end
        end
    end
    if stuck && ~isempty(steps), steps(1,:) = []; end      %the immobile particle itself
end

function one = removeLeakSteps(one,two,leak,tolerance)
    %a small step in channel 1 at the moment color 2 changes is a leak
    before = @(steps,k) steps(max(k-1,1),3)*(k > 1);
    for k = size(one,1):-1:2
        for j = find(abs(two(:,1)-one(k,1)) <= tolerance)'
            if one(k,3) > 0 && before(one,k) > 0 && abs(one(k,3)-before(one,k)) <= leak*abs(two(j,3)-before(two,j))
                one(k,:) = []; break
            end
        end
    end
end

function edges = split(v,first,last,single,p)
    %splits the signal at the best step, as long as the step is large enough
    edges = [first; last+1]; x = v(first:last); n = numel(x); m = p.bitMinFrames;
    if n < 2*m, return, end
    k     = (m:n-m)'; total = cumsum(x);
    left  = total(k)./k; right = (total(n)-total(k))./(n-k);
    [~,b] = max(k.*(n-k)/n.*(left-right).^2);
    low   = median(x(1:k(b))); high = median(x(k(b)+1:n));
    noise = 1.4826*median(abs(x-[low*ones(k(b),1); high*ones(n-k(b),1)]));
    if abs(high-low) < max([p.bitStep*single, p.bitNoise*noise, p.bitRelative*min(low,high)]), return, end
    a = split(v,first,first+k(b)-1,single,p); c = split(v,first+k(b),last,single,p);
    edges = [a; c(2:end)];
end

function seen = crossed(T,trap,time,change,p)
    %a trace that gets into the trap from outside around this time, or for a
    %loss (change < 0) one that goes from the trap to outside
    T    = T(T.movie == trap.movie & abs(T.time-time) <= p.bitApproach,:);
    d    = hypot(T.x-trap.x,T.y-trap.y);
    in   = d <= p.trapRadius & abs(T.z) <= p.trapHeight; out = d > 2*p.trapRadius | T.z < -2*p.trapHeight;
    seen = false;
    for id = unique(T.trace(in))'
        t = T.trace == id;
        if change > 0, seen = seen || any(T.time(t & out) < max(T.time(t & in)));
        else,          seen = seen || any(T.time(t & out) > min(T.time(t & in))); end
    end
end
