
if isempty(gcp('nocreate'))
    parpool(7);
end

p = gcp("nocreate");

[pars,fn1,fn2] = makeDelayExpsParamsFP(2,240:30:420);
results = cell(1,length(pars));
times = zeros(1,length(pars));

group = 0;

while group * p.NumWorkers < length(pars)
    parfor i = (group * p.NumWorkers + 1):((group+1) * p.NumWorkers)
        expParams = pars(i);
        tic
        res = struct();
        [res.rhoRec, res.rhoHist] = FokkerPlanck(expParams);
        results{i} = res;
        times(i) = toc;
    end
    
    for i = (group * p.NumWorkers + 1):((group+1) * p.NumWorkers)
        expParams = pars(i);
        folder = fn1(expParams, i);
        postfix = fn2(expParams, i);
        if ~isfolder(folder)
            mkdir(folder)
        end
        result = results{i};
        time = times(i);
        save(FPFilePath(folder,"FPData",postfix), "result", "expParams", "time")
    end
    group = group + 1;
end