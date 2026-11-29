function [h_oC,p_oC,h_cC,p_cC,h_cS,p_cS] = kstest2_data(xData1, xData2)

[oC1,~,cC1,~,cS1] = processMCData(xData1, false);
[oC2,~,cC2,~,cS2] = processMCData(xData2, false);
cS1 = cS1{1};
cS2 = cS2{1};

[h_oC,p_oC,s_oC] = kstest2(oC1, oC2);
[h_cC,p_cC,s_cC] = kstest2(cC1, cC2);
[h_cS,p_cS,s_cS] = kstest2(cS1, cS2);

results = table([h_oC; h_cC; h_cS], [p_oC; p_cC; p_cS], ...
    [s_oC; s_cC; s_cS], ...
    'VariableNames', {'TestResult', 'PValue', 'TestStatistic'}, ...
    'RowNames', {'oC', 'cC', 'cS'});

fig = figure;
uitable(fig, "Data", results{:,:}, ...
    "ColumnName", results.Properties.VariableNames, ...
    "RowName", results.Properties.RowNames,    ...
    "Position", [200 200 600 170]);
fontsize(getFontSize(), "points")