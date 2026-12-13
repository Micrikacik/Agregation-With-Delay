
% Setup before run:
d = 1;
stepDelays = 0:30:180;
rngSeeds = 2:10;
poolsize = 7;

[pars,fn1,fn2] = makeDelayExpsParamsFP(d, stepDelays, rngSeeds);
results = cell(numel(pars), 1);
times = zeros(numel(pars), 1);

if isempty(gcp('nocreate'))
    if isempty(poolsize)
        parpool;
    else
        parpool(poolsize);
    end
end
p = gcp("nocreate");

N = numel(pars);
W = p.NumWorkers;

for startIdx = 1:W:N
    endIdx = min(startIdx + W - 1, N);

    parfor i = startIdx:endIdx
        expParams = pars(i);

        tStart = tic;
        res = struct();
        [res.rhoRec, res.rhoHist] = FokkerPlanck(expParams);
        results{i} = res;
        times(i) = toc(tStart);
    end

    for i = startIdx:endIdx
        expParams = pars(i);
        folder = fn1(expParams, i);
        postfix = fn2(expParams, i);

        if ~isfolder(folder)
            mkdir(folder);
        end

        result = results{i};
        time = times(i);

        save(FPFilePath(folder, "FPData", postfix), ...
             "result", "expParams", "time");
    end
end
