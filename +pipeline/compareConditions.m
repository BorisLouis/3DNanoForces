function compareConditions(sets,results,folder,p)
%COMPARECONDITIONS compares datasets measured at different voltages or
%frequencies. Saves the figures and a table with all numbers per dataset.
%   sets    : table from io.findDatasets
%   results : one analysis.summarize per row of sets
    series = analysis.findSeries(sets);
    for i = 1:numel(series)
        s = series(i);
        name = matlab.lang.makeValidName(sprintf('%s_%s',s.variable,strrep(strrep(s.name,', ','_'),' ','')));
        io.saveFigure(plots.conditionCurves(sets,results,s,p),source(folder,name),'trapping_over_time',p);
    end
    io.saveFigure(plots.conditionTrends(sets,results,series,p),source(folder,'all_series'),'trends',p);

    T = sets; T.movies = arrayfun(@(R) numel(R.rate),results)';
    for f = {'rate','bulk','dwell','held','stuck'}
        T.(f{1})           = arrayfun(@(R) mean(R.(f{1}),'omitnan'),results)';
        T.([f{1} '_sem'])  = arrayfun(@(R) std(R.(f{1}),'omitnan')/sqrt(numel(R.rate)),results)';
    end
    T.sliding = arrayfun(@(R) mean(R.sliding(:)),results)';     %at the same time, mean while the field is on
    writetable(T,[io.outputName(source(folder,'all_series'),'summary',p) '.csv']);
    disp(removevars(T,'file'))
end

function data = source(folder,name)
    data.info.folder = folder; data.info.name = name;
end
