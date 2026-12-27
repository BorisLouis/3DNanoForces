function [traps,bits] = trapSequences(traps,data,p)
%TRAPSEQUENCES order in which particles arrive in each trap, such as 1-1-2
%   Particles in one trap are too close to be tracked separately, but every
%   extra particle adds its intensity to the spot. An arrival is therefore
%   the moment a color appears in a trap, or a lasting step up of its
%   intensity. Both must be at least p.bitStep times the intensity of a
%   free particle of that color.
%   traps : gets the columns
%       sequence : colors in order of arrival while the field is on. Colors
%                  that arrive together (within p.bitTogether) are written 1+2
%       nBits    : number of arrivals
%       kept     : true if no particle left before the field was switched off
%   bits  : table with one row per change
%       row (in traps), color, time, change (1 arrival, -1 loss), number (of
%       particles of this color after it), level (intensity after it),
%       seen (true if a particle was tracked on its way into the trap)
    bits = table('Size',[0 7],'VariableTypes',[repmat({'double'},1,6) {'logical'}],...
        'VariableNames',{'row','color','time','change','number','level','seen'});
    single = arrayfun(@(d) freeIntensity(d.tracks,p),data);
    for i = 1:height(traps)
        found = arrayfun(@(c) findSteps(multicolor.trapSignal(data,traps(i,:),c,p),single(c),p),1:2,'UniformOutput',false);
        found{1} = removeLeakSteps(found{1},found{2},p.ghostFactor*data(1).info.ghosts.leak,p.bitMinFrames*data(1).info.frameTime);
        for c = 1:2
            steps  = found{c};
            number = 0;
            for k = 1:size(steps,1)
                number = max(number+steps(k,2),steps(k,3) > 0);
                if steps(k,3) == 0, number = 0; end
                seen   = steps(k,2) > 0 && approached(data(c).tracks,traps(i,:),steps(k,1),p);
                bits(end+1,:) = {i,c,steps(k,1),steps(k,2),number,steps(k,3),seen}; %#ok<AGROW>
            end
        end
    end
    bits = sortrows(bits,{'row','time'});
    traps.sequence = strings(height(traps),1);
    traps.nBits    = zeros(height(traps),1);
    traps.kept     = false(height(traps),1);
    for i = 1:height(traps)
        b = bits(bits.row == i,:); in = b(b.change > 0,:);
        for k = 1:height(in)
            sign = '-';
            if k == 1, sign = ''; elseif in.color(k) ~= in.color(k-1) && in.time(k)-in.time(k-1) <= p.bitTogether, sign = '+'; end
            traps.sequence(i) = traps.sequence(i)+sign+in.color(k);
        end
        traps.nBits(i) = height(in);
        traps.kept(i)  = height(in) > 0 && all(b.change > 0);
    end
end

function single = freeIntensity(T,p)
    %typical intensity of one particle, away from the interface
    T       = analysis.selectTraces(T(T.z < -p.trapHeight & ~isnan(T.intensity),:),p.traceMinFrames);
    [~,~,n] = analysis.traceLimits(T.trace);
    single  = median(accumarray(n,T.intensity,[],@median));
end

function steps = findSteps(S,single,p)
    %[time, change, level] of the appearance, the intensity steps and the loss
    steps = zeros(0,3);
    S     = S(S.time >= p.fieldOn & S.time <= p.fieldOff,:);
    if height(S) < p.bitMinFrames, return, end
    stay  = cumsum([1; diff(S.time) > p.bitGap]);          %not seen for longer: it left
    for s = find(accumarray(stay,1) >= p.bitMinFrames)'
        t     = S.time(stay == s);
        v     = movmedian(S.intensity(stay == s),5);
        edges = split(v,1,numel(v),single,p);
        level = arrayfun(@(a,b) median(v(a:b)),edges(1:end-1),edges(2:end)-1);
        level(level < p.bitStep*single) = 0;               %nothing there, or only a leak
        level = [0; level; 0]; time = [t(edges(1:end-1)); t(end)];
        if t(end) >= p.fieldOff-p.bitGap, level(end) = level(end-1); end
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

function seen = approached(T,trap,time,p)
    %a trace that comes from outside the trap and gets into it around this time
    T    = T(T.movie == trap.movie & abs(T.time-time) <= p.bitApproach,:);
    d    = hypot(T.x-trap.x,T.y-trap.y);
    in   = d <= p.trapRadius & abs(T.z) <= p.trapHeight; out = d > 2*p.trapRadius | T.z < -2*p.trapHeight;
    seen = false;
    for id = unique(T.trace(in))'
        t = T.trace == id;
        seen = seen || any(T.time(t & out) < max(T.time(t & in)));
    end
end
