clear all
clc

%==============
% For 1000 run

rng('default')

nRun = 1000;
dim = 10;

w = rand(nRun, dim);
x = rand(nRun, dim);

addpath_toolbox

tic
val = Compute_Opt1D_OST_EXP1_vec_V3(x, w)
toc

