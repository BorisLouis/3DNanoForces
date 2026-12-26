function traps = compareTraps(data,p)
%COMPARETRAPS lists the traps of each movie with the colors found in them
%   Events of both colors at most 2 x p.trapRadius apart are in one trap.
%   traps : table with one row per trap and movie
%       kind : 'only color 1', 'only color 2', 'both together' (at the same
%              time) or 'both in turn' (at different times)
%       events1, events2 : rows of the events in data(1) and data(2)
%       overlap : longest time (s) both colors are trapped together
%       distance : median distance (nm) between the particles in that time
%       correlation : correlation of their XY steps. Close to 1 means that
%              they move as one: attached particles, or one particle that is
%              visible in both channels.
    E      = [data(1).events; data(2).events];
    color  = [ones(height(data(1).events),1); 2*ones(height(data(2).events),1)];
    number = [(1:height(data(1).events))'; (1:height(data(2).events))'];
    traps  = table('Size',[0 11],'VariableTypes',[{'double','double','double','string'} repmat({'cell'},1,2) repmat({'double'},1,5)],...
        'VariableNames',{'movie','x','y','kind','events1','events2','tStart','tEnd','overlap','distance','correlation'});
    for m = data(1).info.movies
        in = find(E.movie == m);
        [~,where] = analysis.groupTraps(E(in,{'x','y'}),p);
        grouped   = analysis.groupTraps(E(in,{'x','y'}),p);
        for t = where.trap'
            r  = in(grouped.trap == t);
            e1 = number(r(color(r) == 1)); e2 = number(r(color(r) == 2));
            [overlap,dist,corrXY] = together(data,e1,e2);
            if isempty(e2),      kind = "only color 1";
            elseif isempty(e1),  kind = "only color 2";
            elseif overlap > 0,  kind = "both together";
            else,                kind = "both in turn";
            end
            traps(end+1,:) = {m,where.x(t),where.y(t),kind,{e1},{e2},min(E.tStart(r)),max(E.tEnd(r)),overlap,dist,corrXY}; %#ok<AGROW>
        end
    end
end

function [overlap,distance,correlation] = together(data,e1,e2)
    %pair of events that overlaps longest
    [overlap,distance,correlation] = deal(0,NaN,NaN);
    A = data(1).events; B = data(2).events;
    for i = e1'
        for j = e2'
            shared = min(A.tEnd(i),B.tEnd(j))-max(A.tStart(i),B.tStart(j));
            if shared <= overlap, continue, end
            a = data(1).tracks(A.firstRow(i):A.lastRow(i),:);
            b = data(2).tracks(B.firstRow(j):B.lastRow(j),:);
            [~,ia,ib] = intersect(a.frame,b.frame);
            if isempty(ia), continue, end
            overlap  = shared;
            pa = a{ia,{'x','y'}}; pb = b{ib,{'x','y'}};
            distance = median(sqrt(sum((pa-pb).^2,2)));
            correlation = NaN;
            if numel(ia) >= 10
                sa = diff(pa); sb = diff(pb);
                correlation = corr(sa(:),sb(:));
            end
        end
    end
end
