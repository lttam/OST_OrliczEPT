
clear all
clc

maxNumCompThreads(1);

typeGG = 'RandLLE'; % log-linear #edges
% typeGG = 'RandSLE'; % sqrt-linear #edges

dsName = 'amazon';
maxKC = 1000;
% % nSS = 20; % #tree (average for Sobolev)
nSS = 1; % #tree (average for Sobolev)

% DD_SS1, 5, 10, 20
load([dsName '_' num2str(maxKC) '_' typeGG '_Graph.mat']);

% nGG: number of 
randSArray = randperm(nGG);
wwGG = GG.Edges.Weight;

DD_SS = cell(nSS, 1);

runTime_Prep = zeros(nSS, 1);
runTime_Dist = zeros(nSS, 1);

% ================
nPair = 10000;
ff = load([dsName '_ID' num2str(nPair) '.mat']);
% ID: Nx2
ID = ff.ID;
DD_OST = zeros(nPair,1);

% parameters
b = 1;
lambda = 1;
a0 = 1;

alpha = 0; % bounded constraint set
% root node
z0_ID = randSArray(1);

% N-function (Phi1)
phi = @(X) exp(X) - X - 1;
invphi = @(y) -Lambert_W(-exp(-y-1), -1)-y-1;

for idSS = 1:nSS

    % ------- FOR EACH S0 (randomly choose) ---------
    s0 = randSArray(idSS);
    
    tic
    disp(['...[' num2str(idSS) '] compute the tree path']);
    % tree path!!!
    [trPP, trDD, trEP] = shortestpathtree(GG, s0, 'OutputForm', 'cell');
    
    disp(['...[' num2str(idSS) '] vector representation for each vertex']);
    
    % ---------------
    % ===For GRAPH===
    % vector representation for each vertex 1 --> nGG
    
    disp('......vector representation for each vertex');
    % length(wwGG): #edges in graph GG (can be reduced into #edges in tree)
    vecGG_VV = zeros(nGG, length(wwGG));
    for ii = 1:nGG % each vertex in graph
        vecGG_VV(ii, trEP{ii}) = 1;
    end
     
    % V2: extract ---> TREE
    sumEdgeVal = sum(vecGG_VV, 1);
    idNZ = find(sumEdgeVal>0);
    vecGG_VV_TR = vecGG_VV(:, idNZ); % spare version of vecGG_VV
    wwGG_TR = wwGG(idNZ);
    
    disp('......vector representation for each distribution');
    % ===For Data===

    % V2: --> spare version
    XX_SI = zeros(N, length(idNZ));
    
    XX_total_mass = zeros(N, 1);

    w_z0 = b*sum(wwGG(trEP{s0})) + a0;

    for ii = 1:N % each distribution
        tmpWW = WW{ii}; % unit-mass for each word
        tmpXX = XX_ID{ii};

        XX_total_mass(ii) = sum(tmpWW);
        
        tmpXX_GG_TR = vecGG_VV_TR(tmpXX, :);        
        tmpWW_GG_TR = repmat(tmpWW, 1, length(idNZ));

        tmpWWXX = tmpXX_GG_TR .* tmpWW_GG_TR;
        XX_SI(ii, :) = sum(tmpWWXX, 1);
    end
    runTime_Prep(idSS) = toc;
   
    % compute the generalized Sobolev transport Lp distance matrix
    ii = ID(:, 1);
    jj = ID(:, 2);

    tmpII_mat = XX_SI(ii, :);
    tmpJJ_mat = XX_SI(jj, :);
    tmpAbsDD_mat = b*abs(tmpII_mat - tmpJJ_mat);

    wwGG_TR_mat = repmat(wwGG_TR', nPair, 1); 
     
    massII = XX_total_mass(ii);
    massJJ = XX_total_mass(jj);

    tic
    % Opt1D for Orlicz-Sobolev transport
    DD_SS_II_opt1D = Compute_Opt1D_OST_EXP1_vec_V3(tmpAbsDD_mat, wwGG_TR_mat);
    DD_SS_II_abs = (w_z0 + 0.5*b*lambda - alpha)*abs(massII - massJJ);

    DD_SS_II = DD_SS_II_abs + DD_SS_II_opt1D;
    runTime_Dist(idSS) = toc;
    
    % save distance matrix
    DD_SS{idSS} = DD_SS_II;
end

runTime_Prep_Avg = runTime_Prep(1);
runTime_Dist_Avg = runTime_Dist(1);

runTime_Dist_ALL = runTime_Prep + runTime_Dist;

runTime_Dist_ALL_Avg = runTime_Dist_ALL(1);

DD_SS1 = DD_SS{1};

paraALL.b = b;
paraALL.lambda = lambda;
paraALL.a0 = a0;
paraALL.alpha = 0;
paraALL.z0_ID = z0_ID;
paraALL.phi = phi;
paraALL.invphi = invphi;

outName = [dsName '_Time_OST_Exp1_V3_' num2str(maxKC) '_' typeGG '_' num2str(nPair) '_S' num2str(nSS) '.mat'];
    
save(outName, 'DD_SS1', ...
     'runTime_Dist', 'runTime_Prep', 'runTime_Dist_ALL', ...
     'runTime_Dist_Avg', 'runTime_Prep_Avg', 'runTime_Dist_ALL_Avg', ...
     'randSArray', 'nSS', 'nPair', 'paraALL');

disp('FINISH !!!');

