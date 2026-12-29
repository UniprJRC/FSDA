classdef FSDAMemoryPlugin < matlab.unittest.plugins.TestRunnerPlugin
    % Linux process snapshots at stage and unittest boundaries.
    % /proc/self is read inside MATLAB. A shell command reading that path
    % would instead measure the external program used to read the file.
    properties (SetAccess=private)
        CsvPath
        StartTimer
    end
    methods
        function obj = FSDAMemoryPlugin(csvPath)
            obj.CsvPath = csvPath;
            obj.StartTimer = tic;
            [fid,msg] = fopen(csvPath,'wt');
            if fid < 0
                error('FSDA:memory:CannotOpen','%s: %s',csvPath,msg)
            end
            cleaner = onCleanup(@() fclose(fid)); %#ok<NASGU>
            fprintf(fid,['UTC,Elapsed_s,Event,Test,RSS_MiB,Anon_MiB,' ...
                'PeakRSS_MiB,Available_MiB,DeltaRSS_MiB\n']);
        end

        function rss = mark(obj,event,testName,previous)
            if nargin < 3
                testName = '';
            end
            if nargin < 4
                previous = NaN;
            end
            stamp = char(datetime('now','TimeZone','UTC', ...
                'Format','yyyy-MM-dd HH:mm:ss.SSS'));
            elapsed = toc(obj.StartTimer);
            proc = readProc('/proc/self/status');
            rss = fieldMiB(proc,'VmRSS');
            anon = fieldMiB(proc,'RssAnon');
            peak = fieldMiB(proc,'VmHWM');
            avail = fieldMiB(readProc('/proc/meminfo'),'MemAvailable');
            delta = rss-previous;
            name = regexprep(char(testName),'[\r\n]+',' ');
            fprintf(['[FSDA-MEM] %s UTC %s %s RSS=%.1f Anon=%.1f ' ...
                'HWM=%.1f Available=%.1f Delta=%.1f MiB\n'], ...
                stamp,event,name,rss,anon,peak,avail,delta)
            % Open and close each row so there is no long-lived file handle.
            [fid,msg] = fopen(obj.CsvPath,'at');
            if fid < 0
                error('FSDA:memory:CannotAppend','%s: %s',obj.CsvPath,msg)
            end
            cleaner = onCleanup(@() fclose(fid)); %#ok<NASGU>
            fprintf(fid,'%s,%.3f,%s,"%s",%.3f,%.3f,%.3f,%.3f,%.3f\n', ...
                stamp,elapsed,event,strrep(name,'"','""'),rss,anon,peak,avail,delta);
        end
    end
    methods (Access=protected)
        function runTest(plugin,pluginData)
            name = pluginData.Name;
            before = plugin.mark('before_test',name);
            runTest@matlab.unittest.plugins.TestRunnerPlugin(plugin,pluginData);
            plugin.mark('after_test',name,before);
        end
    end
end

function text = readProc(path)
text = '';
fid = fopen(path,'r');
if fid < 0
    return
end
cleaner = onCleanup(@() fclose(fid)); %#ok<NASGU>
text = fread(fid,Inf,'*char')';
end

function value = fieldMiB(text,field)
token = regexp(text,['(?m)^' field ':\s+(\d+)\s+kB'],'tokens','once');
if isempty(token)
    value = NaN;
else
    value = str2double(token{1})/1024;
end
end
