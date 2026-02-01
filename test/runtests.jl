using Phy
using Test

readdir = "/home/glynch/Documents/Analysis/kilosort/results/109962"

good_ids,
good_best_channel,
good_times,
good_ampls,
mua_ids,
mua_best_channel,
mua_times,
mua_ampls = get_sp_time_best_ampl_by_level(readdir)
