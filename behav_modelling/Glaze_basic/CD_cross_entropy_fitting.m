% Takes sequences of samples, computes trial-wise choice probabilities
% using Glaze model with specified hazard rate (H), generative distribution
% gain factor (B) and noise, and computes cross-entropy error term (e) with
% respect to observed responses.

% pm(1:3) = [H, oB, noise] CD: changed to oddball

function e = CD_cross_entropy_fitting(pm)

% Retrieving global variables from initializing script
global LLRin choices nsamps probe_loc oddball_idx

% Looping through PSO particles
for p = 1:size(pm,1)
    % Hlo
    % Generate choice probabilities given current parameter set
    CPs_Hlo = CD_sim_fast(LLRin.Hlo,nsamps.Hlo,probe_loc.Hlo,oddball_idx.Hlo,pm(p,1),pm(p,3),pm(p,4));
    CPs_Hlo(CPs_Hlo==1) = 0.9999; CPs_Hlo(CPs_Hlo==0) = 0.0001;  % adjusting extreme CPs that lead to inf cross-entropy values
    
    % Hhi
    % Generate choice probabilities given current parameter set
    CPs_Hhi = CD_sim_fast(LLRin.Hhi,nsamps.Hhi,probe_loc.Hhi,oddball_idx.Hhi,pm(p,2),pm(p,3),pm(p,4));
    CPs_Hhi(CPs_Hhi==1) = 0.9999; CPs_Hhi(CPs_Hhi==0) = 0.0001;  % adjusting extreme CPs that lead to inf cross-entropy values


    % Calculate cross-entropy between model choice probabilities and observed responses
    e(p,1) = -sum(sum((ones(size(choices.Hlo))-choices.Hlo).*log(1-CPs_Hlo)+(choices.Hlo.*log(CPs_Hlo)))) + ...
             -sum(sum((ones(size(choices.Hhi))-choices.Hhi).*log(1-CPs_Hhi)+(choices.Hhi.*log(CPs_Hhi))));
    
    % assert(~isnan(e(p)),'ERF=nan for param set H=%1.4f, B=%1.4f, noise=%1.4f...',pm(p,1),pm(p,2),pm(p,3))
end