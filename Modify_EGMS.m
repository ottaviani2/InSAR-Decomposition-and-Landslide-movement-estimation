clear; clc;

insar_Data = ["G:\Il mio Drive\Dottorato\UPGRADE\Case_Studies\Alcoy_Spain\gis\shape\csv\846_small_rotated.csv"; 
              "G:\Il mio Drive\Dottorato\UPGRADE\Case_Studies\Alcoy_Spain\gis\shape\csv\226_small_rotated.csv"; 
              "G:\Il mio Drive\Dottorato\UPGRADE\Case_Studies\Alcoy_Spain\gis\shape\csv\845_small_rotated.csv"];

data{1} = readtable(insar_Data(1),'ReadVariableNames', true);
data{2} = readtable(insar_Data(2),'ReadVariableNames', true);
data{3} = readtable(insar_Data(3),'ReadVariableNames', true);

%%
for i = 1:(size(data,2))
    data{i}.easting = data{i}.X;
    data{i}.northing = data{i}.Y;
    data{i}.X = [];
    data{i}.Y = [];
    writetable(data{i},[insar_Data{i}(1:end-4) '_new.csv'],'Delimiter',';');
end