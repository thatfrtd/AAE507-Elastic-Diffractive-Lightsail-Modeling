clear;
clc;
close all;

%% Project paths
projectDir = "C:\Users\aguti\OneDrive - purdue.edu\Purdue\PhD\5th Semester\AAE 507\Project";

repoDir = fullfile(projectDir, ...
    "AAE507-Elastic-Diffractive-Lightsail-Modeling");

cd(repoDir);
addpath(genpath(repoDir));

%% Hermite surrogates
fitFiles = [
    fullfile(projectDir, ...
    "NNA_HQ_mono_N131_532nm", "NNA_HQ_Hermite.mat")
    fullfile(projectDir, ...
    "HQ_G_m30_m1", "HQ_G_m30_m1.mat")
    fullfile(projectDir, ...
    "HQ_G_global", "HQ_G_global.mat")
    ];

%% Verify that all files exist
for k = 1:numel(fitFiles)
    assert(isfile(fitFiles(k)), ...
        'Missing surrogate: %s', fitFiles(k));

    fprintf('Found: %s\n', fitFiles(k));
end

%% Mesh discretization
n = 14;

%% Run both 1 AU and sub-L1 equilibrium studies
out = RUN_flexible_equilibrium_studies(fitFiles,n);