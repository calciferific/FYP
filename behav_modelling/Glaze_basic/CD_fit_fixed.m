% Uses Glaze model to generate finite number of observed choices for a
% given combination of H (hazard rate), B (gain) and noise parameters, and
% attempts to recover parameters using particle swarm optimization

% ntrials = number of trials to simulate
% i = iteration number
% pm(1:3) = [H, oB, noise] (CD: uncomment?)

function [pm_fit,err] = CD_fit_fixed(subj)

% Set global variables to pass to PSO algorithm CD added probe_loc
global LLRin choices nsamps probe_loc oddball_idx

% Path stuff CD: changed to match my computer
addpath C:\Users\T490s\Documents\University\FYP\Behavioural_model\CD_Attempt\behav_modelling\particle_swarm_Glaze
addpath C:\Users\T490s\Documents\University\FYP\Data
addpath C:\Users\T490s\Documents\University\FYP\Behavioural_model\CD_Attempt\behav_modelling\particle_swarm_Glaze\hiddenutils
addpath C:\Users\T490s\Documents\University\FYP\Behavioural_model\CD_Attempt\behav_modelling\particle_swarm_Glaze\nnet
addpath C:\Users\T490s\Documents\University\FYP\Behavioural_model\CD_Attempt\behav_modelling\particle_swarm_Glaze\testfunctions
loadpath = 'C:\Users\T490s\Documents\University\FYP\Data';
savepath = 'C:\Users\T490s\Documents\University\FYP\Behavioural_model\CD_Attempt\Fits\';

% Define parameter estimation settings
range_p.H = [0.00001 0.5];  % parameter bounds
range_p.oB = [-2 2]; %CD parameter holding weight of oddballs deleted B
range_p.noise = [0.0001 10];

mv = [0.005;...  % Hlo  % maximum particle velocities
    0.005;...    % Hhi
    0.01;...
    0.2]';

seeds.H = [0.08 0.03];  % good seed distributions for a selection of particles - [mean sd]
seeds.oB = [0 0.5]; %CD oddball deleted B param
seeds.noise = [1 0.5];

% Seed random number generator
seed = round(sum(100*clock)); %never the same seed
rand('state', seed);

% Load data for current subject CD: Changed to my subjects 
allsubj = {'PM', '0325Y', '2652J', '5656Z', '3160S', '5676M', '4741E', '1072R', '3111C', '5478E', '1429S', '9896L', '1329A', '8718C', '4366A', '3509M', '5677O', '9530A', '2004M', '4033J', '7077C', '1705C', '0606J-0406J', '0506M', '1906C'}; %CD: my subjects deleted 7083M and 2206S (not found)

subji = find(strcmp(allsubj,subj));
fprintf('Pulling behavioural data for subject %d of %d: %s\n',subji,length(allsubj),subj)

%CD INITIATING VARIABLES STRUCTURES
LLRin=struct; LLRin.Hlo = {}; LLRin.Hhi = {};
choices=struct; choices.Hlo = []; choices.Hhi = [];
probe_loc=struct; probe_loc.Hlo = []; probe_loc.Hhi = [];
stim_loc=struct; stim_loc.Hlo = {}; stim_loc.Hhi = {};
oddball_idx=struct; oddball_idx.Hlo = {}; oddball_idx.Hhi = {};
stim_dist=struct; stim_dist.Hlo = {}; stim_dist.Hhi = {};
nsamps=struct; nsamps.Hlo = []; nsamps.Hhi = [];

%CD create structure for Behaviour and Sample Sequence folders
behav_dir = dir([loadpath,filesep,subj,filesep,'Behaviour']);
behav_dir = behav_dir(3:end);

num1 = 0;
num2 = 0;
%CD loop and extract behav and sample files from each block
for b = 1:length(behav_dir)
    if behav_dir(b).bytes > 6000

        block = behav_dir(b).name;
        load([loadpath,filesep,subj,filesep,'Behaviour',filesep,block])
        load([loadpath,filesep,subj,filesep,'Sample_seqs',filesep,block])
    
        % Converting sample and choice values to appropriate signs for choice
        % regressions CD: what is this doing?
        stimIn = round(stimIn.*-1);
        oddball_positions = round(oddball_positions.*-1);
        
        Cchoices = Behav(:,2);    
        Cchoices(Cchoices==-1) = 0;

        %CD low Hazard rate
        if gen.H == 0.05
            num1 = num1+1;
            oddball_idx.Hlo{end+1,1} = find(oddball);
            %CD Change values of stimIn at oddball values to correct oddball values
            for x = 1:length(oddball_idx.Hlo{num1})
                stimIn(oddball_idx.Hlo{num1}(x)) = oddball_positions(oddball_idx.Hlo{num1}(x));
            end
        
            % Convert stimulus values to LLRs CD: what is this doing
            CLLRin = log(normpdf(stimIn,gen.mu(2)*-1,gen.sigma(2))./normpdf(stimIn,gen.mu(1)*-1,gen.sigma(1)));
        
            %CD transpose choices matrix to be only 1 row so I can concatenate them
            Cchoices = Cchoices.';
        
            % Concatenate array of trials and blocks
            stim_loc.Hlo{end+1,1} = stimIn; %CD array of stimulus locations, stim locations replaced where oddballs present
            LLRin.Hlo{end+1,1} = CLLRin;
            choices.Hlo = [choices.Hlo; Cchoices]; %CD array of participant choices
            stim_dist.Hlo{end+1,1} = distseqs; %CD array of distributions
            probe_loc.Hlo = [probe_loc.Hlo; find(probe)]; % CD array of probe location index
        end

        %CD high hazard rate
        if gen.H == 0.2
            num2 = num2+1;
            oddball_idx.Hhi{end+1,1} = find(oddball);

            %CD Change values of stimIn at oddball values to correct oddball values
            for x = 1:length(oddball_idx.Hhi{num2})
                stimIn(oddball_idx.Hhi{num2}(x)) = oddball_positions(oddball_idx.Hhi{num2}(x));
            end

            % Convert stimulus values to LLRs CD: what is this doing
            CLLRin = log(normpdf(stimIn,gen.mu(2)*-1,gen.sigma(2))./normpdf(stimIn,gen.mu(1)*-1,gen.sigma(1)));

            %CD transpose choices matrix to be only 1 row so I can concatenate them
            Cchoices = Cchoices.';

            % Concatenate array of trials and blocks
            stim_loc.Hhi{end+1,1} = stimIn; %CD array of stimulus locations, stim locations replaced where oddballs present
            LLRin.Hhi{end+1,1} = CLLRin; %CDreplace??
            %choices = [choices; Cchoices(~isnan(Behav(:,3)),:)]; CD: why is it like that??
            choices.Hhi = [choices.Hhi; Cchoices]; %CD array of participant choices
            stim_dist.Hhi{end+1,1} = distseqs; %CD array of distributions
            probe_loc.Hhi = [probe_loc.Hhi; find(probe)]; % CD array of probe location index
        end
    end
end

for b = 1:length(LLRin)  % CD calculating number of samples per block, to be passed on to objective function calculation for fast indexing
    for x = 1:length(LLRin.Hlo)
        nsamps.Hlo(x,1) = length(LLRin.Hlo{x});
    end

    for x = 1:length(LLRin.Hhi)
        nsamps.Hhi(x,1) = length(LLRin.Hhi{x});
    end
end

% Defining PSO options (see pso_Trelea_vectorized.m for details)
P(1)=0;  P(2)=1500;     P(3)=300;    P(4:13)=[1.6 1.9 0.9 0.4 400 1e-25 250 NaN 0 1];
% display  n_iterations  n_particles       acceleration, inertia, tolerance, etc

% Seeding first n particles with parameters drawn from realistic distributions
n_seeded = 35;
PSOseedValue=[];

PSOseedValue(1:n_seeded,end+1) = seeds.H(1)+(randn(n_seeded,1).*seeds.H(2));  % Hlo
if ~isempty(find(PSOseedValue(:,end)<range_p.H(1))), PSOseedValue(find(PSOseedValue(:,end)<range_p.H(1)),end) = range_p.H(1); end
if ~isempty(find(PSOseedValue(:,end)>range_p.H(2))), PSOseedValue(find(PSOseedValue(:,end)>range_p.H(2)),end) = range_p.H(2); end

PSOseedValue(1:n_seeded,end+1) = seeds.H(1)+(randn(n_seeded,1).*seeds.H(2));  % Hhi
if ~isempty(find(PSOseedValue(:,end)<range_p.H(1))), PSOseedValue(find(PSOseedValue(:,end)<range_p.H(1)),end) = range_p.H(1); end
if ~isempty(find(PSOseedValue(:,end)>range_p.H(2))), PSOseedValue(find(PSOseedValue(:,end)>range_p.H(2)),end) = range_p.H(2); end

%CD: changed from B to oddball
PSOseedValue(1:n_seeded,end+1) = seeds.oB(1)+(randn(n_seeded,1).*seeds.oB(2));
if ~isempty(find(PSOseedValue(:,end)<range_p.oB(1))), PSOseedValue(find(PSOseedValue(:,end)<range_p.oB(1)),end) = range_p.oB(1); end
if ~isempty(find(PSOseedValue(:,end)>range_p.oB(2))), PSOseedValue(find(PSOseedValue(:,end)>range_p.oB(2)),end) = range_p.oB(2); end

PSOseedValue(1:n_seeded,end+1) = seeds.noise(1)+(randn(n_seeded,1).*seeds.noise(2));
if ~isempty(find(PSOseedValue(:,end)<range_p.noise(1))), PSOseedValue(find(PSOseedValue(:,end)<range_p.noise(1)),end) = range_p.noise(1); end
if ~isempty(find(PSOseedValue(:,end)>range_p.noise(2))), PSOseedValue(find(PSOseedValue(:,end)>range_p.noise(2)),end) = range_p.noise(2); end

% Concatenating parameter ranges
par_range = [range_p.H; range_p.H; range_p.oB; range_p.noise]; %CD: changed to oddball and added 2nd H param

% Randomly seeding remaining particles within prespecified bounds
PSOseedValue(size(PSOseedValue,1)+1:P(3),1:size(PSOseedValue,2)) = normmat(rand([P(3)-n_seeded,size(PSOseedValue,2)]),par_range',1);

% Running PSO routine
[output,te,tr] = pso_Trelea_vectorized_Glaze('CD_cross_entropy_fitting',length(mv),mv,par_range,0,P,'goplotpso',PSOseedValue);

% Store parameter estimates
pm_fit = output(1:end-1);
err = output(end);

% Save generative stats and fitted parameters for this iteration
save([savepath,subj,'_fixed_fit.mat'],'pm_fit','err','gen','P','PSOseedValue','seeds','range_p','te','tr')