
%To be used with nDEP data1


tracesOut = trackRes.traces;
minSize = 10;%number of frame the traces needs to last to be plotted.
id = 1;
%
idx2Use = cell2mat(tracesOut(:,2));
data2Use = tracesOut(idx2Use==id,1);
expTime = 0.008;
figure
hold on
for i = 1:size(data2Use,1)
    coin = rand(1);
    currTrace = data2Use{i,1};
if (height(currTrace) > minSize)
        colPlot = currTrace.col;
        rowPlot = currTrace.row;
        zPlot   = currTrace.z;
        tPlot   = (currTrace.t-currTrace.t(1))*expTime;
        tPlot   = tPlot/(max(tPlot));
        plot3(colPlot,rowPlot,zPlot)
%plot with time color coding
%patch([colPlot(:)' nan],[rowPlot(:)' nan],[zPlot(:)' nan],[tPlot(:)' nan],'EdgeColor','interp','FaceColor','none')
end
    CM(i,:) = [mean(currTrace.row),mean(currTrace.col),mean(currTrace.z)];
    maxFr(i,:) = max(currTrace.t);
end



%% 

%StaticTrace = X = 3966, Y =36495, Z= 1240;

%moving Trace: X = 4771, Y = 37185, Z = 920


%%

minSize = 10;
id = 1;

idx2Use = cell2mat(tracesOut(:,2));
data2Use = tracesOut(idx2Use==id,1);
expTime = 0.008;

% Reference coordinates [col, row, z]
staticRef  = [3966, 36495, 1240];
movingRef  = [4771, 37185, 920];
searchRadius = 500;



CM = zeros(size(data2Use,1), 3);
maxFr = zeros(size(data2Use,1), 1);

for i = 1:size(data2Use,1)
     currTrace = data2Use{i,1};
    if (height(currTrace) > minSize)
   
    CM(i,:) = [mean(currTrace.col), mean(currTrace.row), mean(currTrace.z)];
    maxFr(i,:) = max(currTrace.t);
    end
end


% --- Now search through CM to find the traces ---
distToStatic = sqrt(sum((CM - staticRef).^2, 2));
[minDistS, staticIdx] = min(distToStatic);
fprintf('Static trace: index %d, distance to ref = %.1f\n', staticIdx, minDistS);

distToMoving = sqrt(sum((CM - movingRef).^2, 2));
[minDistM, movingIdx] = min(distToMoving);
fprintf('Moving trace: index %d, distance to ref = %.1f\n', movingIdx, minDistM);

% --- Extract z vs time ---
staticTrace_data = data2Use{staticIdx, 1};
staticZ = staticTrace_data.z;
staticT = (staticTrace_data.t - staticTrace_data.t(1)) * expTime;

movingTrace_data = data2Use{movingIdx, 1};
movingZ = movingTrace_data.z;
movingT = (movingTrace_data.t - movingTrace_data.t(1)) * expTime;

% --- Plot ---
figure
hold on
plot(staticT, staticZ, 'g', 'LineWidth', 2, 'DisplayName', 'Static trace')
plot(movingT, movingZ, 'r', 'LineWidth', 2, 'DisplayName', 'Moving trace')
xlabel('Time (s)')
ylabel('Z position')
legend
title('Axial (Z) position over time')


% --- Find 5 closest traces to static reference ---
[sortedDistS, sortedIdxS] = sort(distToStatic);
static5Idx = sortedIdxS(1:5);
fprintf('5 closest static traces: %s (distances: %s)\n', num2str(static5Idx'), num2str(sortedDistS(1:5)'));

% --- Find 5 closest traces to moving reference ---
[sortedDistM, sortedIdxM] = sort(distToMoving);
moving5Idx = sortedIdxM(1:5);
fprintf('5 closest moving traces: %s (distances: %s)\n', num2str(moving5Idx'), num2str(sortedDistM(1:5)'));

% --- Plot z vs time for all 5 static traces ---
figure
subplot(2,1,1)
hold on
for k = 1:5
    tr = data2Use{static5Idx(k), 1};
    t_k = (tr.t - tr.t(1)) * expTime;
    plot(t_k, tr.z, 'DisplayName', sprintf('Static #%d (idx %d)', k, static5Idx(k)))
end
xlabel('Time (s)'); ylabel('Z position')
title('5 closest to static reference')
legend

% --- Plot z vs time for all 5 moving traces ---
subplot(2,1,2)
hold on
for k = 1:5
    tr = data2Use{moving5Idx(k), 1};
    t_k = (tr.t - tr.t(1)) * expTime;
    plot(t_k, tr.z, 'DisplayName', sprintf('Moving #%d (idx %d)', k, moving5Idx(k)))
end
xlabel('Time (s)'); ylabel('Z position')
title('5 closest to moving reference')
legend



%% 

idxStatic=856;
idxMov = 802;

figure
subplot(1,2,1)
trStat = data2Use{idxStatic, 1};
trMov  = data2Use{idxMov, 1};

plot3(trStat.col,trStat.row,trStat.z)
hold on
plot3(trMov.col,trMov.row,trMov.z)
axis image

subplot(1,2,2)

plot(trStat.z(1:150))
hold on
plot(trMov.z(1:150))
axis square

disp(mean(trStat.z(1:150)))
disp(std(trStat.z(1:150)))
disp(mean(trMov.z(1:150)))
disp(std(trMov.z(1:150)))