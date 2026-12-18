function testing = testing(subj)

loadpath = 'C:\Users\T490s\Documents\University\FYP\Data';
behav_dir = dir([loadpath,filesep,subj,filesep,'Behaviour']);
behav_dir = behav_dir(3:end);

oddball_idx = {};

load([loadpath,filesep,subj,filesep,'Behaviour',filesep,block])
load([loadpath,filesep,subj,filesep,'Sample_seqs',filesep,block])

for b = 1:length(behav_dir)
    for x = 1:sum(oddball)
        stimIn(oddball_idx{b}(x)) = oddball_positions(oddball_idx{b}(x));
    end
end