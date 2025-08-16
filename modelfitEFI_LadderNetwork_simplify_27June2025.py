# modelfit_efi_ladder_network_simplfied.py
# Script to fit EFI profiles to a "lumped parameter" ladder network
# that models the cochlea as discrete longitudinal and transversal
# impedances. The equations are based on Vanpoucke, 2004 (Eq. 8 - 11).

import matplotlib.pyplot as plt
import numpy as np
import scipy.io as sio
import scipy.optimize as opt
import subject_data as s_d
import create_ladder_network_simple as cln


def obj_func(par, zdatal, a, wt_val):  # objective function for optimizing
	vals = cln.create_ladder_network_simple(par, a)

	ret0 = np.power((zdatal[:] - vals), 2)
	# Now add weighting
	ret1 = ret0 * wt_val
	ret2 = np.nanmean(ret1)

	# return just the mean squared error as a scalar
	print('mean squared error: ', ret2)
	return ret2


def fit_error(zdata2, res_est):
	return 0

# Run-time options %
use_fwd_model = False
ladderplot = True  # Whether to plot the resistance values
use_CT = False
use_thresh = False
batch_mode = False
n_elec = 16
elec_basalpos = 30
elec_separation = 1.1
rt_init_val = 10000
rt_low_val = 200
rt_high_val = 75000
rl_init_val = 200
rl_low_val = 40
rl_high_val = 8000
max_profile = 0
elecorder = range(n_elec)  # for devices other than Cochlear

# wt_trans = 0.001
# wt_long = 0.002
# w_dist = [0, 1, 1, 0.5, 0.5, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
w_dist = [0, 4, 4, 1, 1, 1, 1, .8, .8, .6, .6, .4, .2, .1, .1, .1]
# w_dist = [0, 1, .8, .8, .2, .2, .2, .2, .2, .2, .2, 0, 0, 0, 0, 0]
# w_dist = [0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
w_dist /= np.sum(w_dist)  # To normalize to sum to 1.o
fp_ladder = {'tolfun': 1e-10, 'maxfuneval': 20000, 'maxiter': 10000}

profile_dir = './subject profiles'
excel_file = './CT_EFI_Thresholds.xls'
subject = ('S28')
efi_file = subject + '_MP_EFIresults.mat'
efi_dir = 'subject_profiles/'
reload = True
fitplot = True


# Subject-specific info
if use_fwd_model:
	load_vals = np.load('test_fwd_output.npz')
	max_profile = load_vals['results']
	ladder_vals = load_vals['ladder_network']
	clevel = 100  # completely making this up for artificial scenarios
	zdata = max_profile
	np.nan_to_num(zdata, nan=0.0)
	#zdata /= (clevel/1000)
	eleclist = np.arange(16)
else:
	result = sio.loadmat(efi_dir + efi_file, simplify_cells = True)
	efiinfo = result['efiInfo']
	clevel = efiinfo['ExpVars']['I_EFI']  # 'efiInfo' from TEST_RUNEFI output
	max_profile = result['MaxProfile']
	zdata = result['MaxProfile'] / (clevel/1000)	# 'MaxProfile' voltages are in millivolts; 'Zdata' is in Ohms
	zdata_test = np.nan_to_num(zdata, copy=False, nan=0.0)
	eleclist = np.array(np.where(result['RepArray'][0, :] > 0))

	# Load CT and threshold data
	if use_thresh:
		retval = s_d.subj_thr_data(subject)
		thr_data = {'thrmp_db': retval[0], 'thrmp': [], 'thrtp_db': retval[1], 'thrtp': [], 'thrtp_sigma': 0.9}
		sig_vals = retval[2]
		espace = retval[3]

	if use_CT:
		ct_vals = s_d.subj_ct_data(subject)
		# # 	old collection of threshold and CT data
		subjectid_efi = result['efirunInfo']['subject']


# DJP: might need to populate some of the above variables from data loaded with subj_ct_data


# Main analysis
a0 = -1*np.ones(15)
a1 = np.diag(a0, -1)
a2 = np.eye(16) + a1
a3 = np.concatenate((np.eye(16), a2), 1)
# A = [np.eye(16), np.eye(16)+np.diag(-1*np.ones((1,15)),-1)]
A = a3[:, 0:31]


## loop on
wv = np.zeros((16,16))
for i in range(n_elec):
	wv = wv + w_dist[i] * np.diag(np.ones(16-i),i)
	wv = wv + w_dist[i] * np.diag(np.ones(16-i),-i)


# The following line removed by DJP 27 June 2025
# zdatal = np.multiply(zdata, wv)
# objfunc = @(rvec) [ZdataL(:) - CreateEFIMatrix_LadderNetwork(rvec,A,WV) ; [Wt*(diff(rvec(1:16)))]' ; ...
#   [Wl*(diff(rvec(17:end)))]'];
rtinit = rt_init_val * np.ones(16)
rlinit = rl_init_val * np.ones(15)
rtlow = rt_low_val * np.ones(16)
rllow = rl_low_val * np.ones(15)
rthigh = rt_high_val * np.ones(16)
rlhigh = rl_high_val  * np.ones(15)
r_bounds = opt.Bounds(np.concatenate((rtlow, rllow)), np.concatenate((rthigh, rlhigh)))
r_init_vals = np.concatenate((rtinit, rlinit))

# The following change made by DJP to change how the weightingof data is done.
rout = opt.minimize(obj_func, x0=r_init_vals,  bounds=r_bounds, args = (zdata, A, wv), options={'disp': True, 'method': 'SLSQP', 'maxiter': 10000})
# rout = opt.minimize(obj_func, x0=r_init_vals,  bounds=r_bounds, args = (zdatal, A, wv, wt, wl), options={'disp': True, 'method': 'SLSQP', 'maxiter': 10000})
r_fitvec = rout.x


wvz = np.ones((16, 16))
np.fill_diagonal(wvz, 0.0)  # make diagonal values zero
zest = cln.create_ladder_network_simple(rout.x,A)
zest = np.reshape(zest,[16,16])
r_error = np.mean( np.power((zdata[:] - zest), 2))

if use_fwd_model:
	vest = zest
else:
	vest = zest * (clevel/1000)		# 'Vest' is in mV, to compare with 'MaxProfile'

np.fill_diagonal(vest, np.nan)
rtvec = r_fitvec[:16]
rlvec = r_fitvec[16:]

# % Auxiliary analysis %
wvzf = np.ones((16,16))	 # "full" estimated impedance profiles, including diagonal values
zestf = cln.create_ladder_network_simple(r_fitvec,A)
zestf = np.reshape(zestf,[16,16])

zestf_flip = np.zeros((16,16))  # create a symmetric version of the impedance profiles
for i in range(-15, 16):
	dvec = np.diag(zestf,i)
	dvec = np.roll(dvec,-i)
	zestf_flip = zestf_flip + np.diag(dvec,i)

zestf_avg = (zestf + zestf_flip)/2

zadjust = np.empty((16,16))  # this gives the amount to adjust impedances when symmetry is imposed
zadjust[:] = np.nan
for i in range(16):  # (just as for the cylindrical cochlear model)
	icap = np.min([i, 15-i])
	irng = range(i-icap, i+icap+ 1)
	# print('i, icap, irng:', i, icap, irng)
	zadjust[irng,i] = zestf[irng,i] / zestf_avg[irng,i]
									# make a static assumption about larger distances
	zadjust[:irng[0]-1, i] = zadjust[irng[0], i]
	zadjust[(irng[-1]+1):16, i] = zadjust[irng[-1], i]


# Plot actual and estimated EFI voltage profiles %
if fitplot:
	# space = max(range(MaxProfile)) * 0.3;
	space = (np.nanmax(max_profile[:]) - np.nanmin(max_profile[:])) * 0.3
	fig0, axs0 = plt.subplots()
	error_txt = f"  Error: {r_error: .2f}"
	print("error_txt: ", error_txt)
	fig0.suptitle(subject+error_txt, fontsize=16, color='blue')

	x_vals = np.arange(16) + 1
	for n in eleclist:					# amplitude profiles
		# col = COrder(mod(n-1,7)+1,:);
		axs0.plot(x_vals, max_profile[:,n]-(n*space), 'black')
		axs0.plot(x_vals, vest[:,n]-(n*space))

	axs0.set_xlim([.5, 16.5])
	axs0.set(xlabel='Electrode', ylabel='Voltage (uV)')  ## check units


# # Compare impedance, threshold, and CT data %

	# fig1, axs1 = plt.subplots(3, 1)
	# axs1[0].plot(x_vals[1:-1], thr_data['thrtp_db'], 'bo-')
	# axs1[0].set_xlim([.5, 16.5])
	# axs1[0].set(xlabel='Electrode', ylabel='Threshold (dB)', title=subject)  ## check units
	# axs1[0].plot(x_vals, thr_data['thrmp_db'], 'ko-')  # Now monopolar
	#
	#
	# axs1[1].plot(x_vals, 1.0 - ct_vals, 'bo-')
	# axs1[1].set(ylabel='Electrode distance (mm)')  ## check units
	#
	# axs1[2].plot(x_vals, rtvec, 'r-')
	# axs1[2].plot(x_vals[1:], rlvec, 'g-')
	# axs1[2].set_xlim([.5, 16.5])
	# axs1[2].set(xlabel='Electrode', ylabel='Impedance (ohms)')  ## check units

	if ladderplot:
		fig1, axs2 = plt.subplots(2, 1)
		fig1.suptitle(subject, fontsize=16, color='blue')

		axs2[0].plot(x_vals, r_fitvec[:16], 'or')
		axs2[0].set(ylabel='Resistance (Ohms)')
		axs2[1].set(ylabel='Resistance (Ohms)')
		axs2[1].set(xlabel='Electrode')
		if use_fwd_model:
			axs2[0].plot(x_vals, ladder_vals[:16], 'ob')
		axs2[1].plot(x_vals[:-1], r_fitvec[n_elec:], 'or')
		if use_fwd_model:
			axs2[1].plot(x_vals[:-1], ladder_vals[n_elec:], 'ob')

	plt.show()

#
# haxes(3) = subplot(3,1,3); hold on;
# hrt = plot(rtvec,'r');
# plot(find(stind(2:14)),rtvec(stind(2:14)),'ro','MarkerFaceColor','r');
# hrl = plot(2:14,rlvec(2:14)*100,'g');
# hra = plot(2:14,amplvec(2:14)*20,'k:');
# legend([hrt hrl hra],{'Rt','Rlx100','Rtotx20'});
# ylabel('Impedance'); xlim([.5 16.5]);
# xlabel('Electrode #');
#
# set(haxes,'Units','Normalized');
# set(haxes(1),'Position',[0.12 0.72 0.79 0.25]);
# set(haxes(2),'Position',[0.12 0.41 0.79 0.25]);
# set(haxes(3),'Position',[0.12 0.09 0.79 0.25]);
#
# figure('Position',[430 72 800 600]);	% 2) Correlations ---------------------------
# subplot(4,2,[1 3]); hold on;
# if ~isempty(posrel)
# 	plot(posabs,rtvec,'o');
# 	plot(posabs(stind),rtvec(stind),'bo','MarkerFaceColor','b');
# 	yrng = max(ylim) - min(ylim);
#     % yrng = range(ylim);
# 	text(posabs,rtvec+.05*yrng,num2str([1:16]'));
# end;
# xlim([0 2]);
# title('Rtrans  vs  Abs. Position');
#
# subplot(4,2,[5 7]); hold on;
# if ~isempty(thrData.thrtp_db)
# 	plot(thrData.thrtp_db,rtvec,'o');
# 	plot(thrData.thrtp_db(stind),rtvec(stind),'bo','MarkerFaceColor','b');
#     yrng = max(ylim) - min(ylim);
# 	% yrng = range(ylim);
# 	text(thrData.thrtp_db,rtvec+.05*yrng,num2str([1:16]'));
# end;
# title('Rtrans  vs  TP Threshold');
#
# subplot(4,2,[2 4]); hold on;
# if ~isempty(posrel)
# 	plot(posabs(3:14),amplvec(3:14),'o');
#     yrng = max(ylim) - min(ylim);
# 	% yrng = range(ylim);
# 	text(posabs(3:14),amplvec(3:14)+.05*yrng,num2str([3:14]'));
# end;
# xlim([0 2]);
# title('Rtotal  vs  Abs. Position');
#
# subplot(4,2,[6 8]); hold on;
# if ~isempty(posrel) && ~isempty(thrData.thrtp_db)
# 	plot(posabs,thrData.thrtp_db,'o');
# 	plot(posabs(stind),thrData.thrtp_db(stind),'bo','MarkerFaceColor','b');
#     yrng = max(ylim) - min(ylim);
# 	% yrng = range(ylim);
# 	text(posabs,thrData.thrtp_db+.05*yrng,num2str([1:16]'));
# end;
# title('TP Threshold  vs  Abs. Position');
#
#
# # Create variable for copy + paste action %
# rself = maxstim / (clevel/1000);
# LadderOut_R = [rtvec(:) [rlvec(:); NaN] amplvec(:) rself(:)];
#
# return;
#
#
#
# % #### Extra, Extra ############################################################ %
# figure('Position',[400 70 800 600]);	% 2) Correlations, rel. position -----------------------
# subplot(4,2,[1 3]); hold on;
# if ~isempty(posrel)
# 	plot(posrel,rtvec,'o');
# 	plot(posrel(stind),rtvec(stind),'bo','MarkerFaceColor','b');
# 	yrng = range(ylim);
# 	text(posrel,rtvec+.05*yrng,num2str([1:16]'));
# end;
# xlim([0 2]);
# title('Rtrans  vs  Rel. Position');
#
# subplot(4,2,[5 7]); hold on;
# if ~isempty(thrData.thrtp_db)
# 	plot(thrData.thrtp_db,rtvec,'o');
# 	plot(thrData.thrtp_db(stind),rtvec(stind),'bo','MarkerFaceColor','b');
# 	yrng = range(ylim);
# 	text(thrData.thrtp_db,rtvec+.05*yrng,num2str([1:16]'));
# end;
# title('Rtrans  vs  TP Threshold');
#
# subplot(4,2,[2 4]); hold on;
# if ~isempty(posrel)
# 	plot(posrel(3:14),amplvec(3:14),'o');
# 	yrng = range(ylim);
# 	text(posrel(3:14),amplvec(3:14)+.05*yrng,num2str([3:14]'));
# end;
# xlim([0 2]);
# title('Rtotal  vs  Rel. Position');
#
# subplot(4,2,[6 8]); hold on;
# if ~isempty(posrel) && ~isempty(thrData.thrtp_db)
# 	plot(posrel,thrData.thrtp_db,'o');
# 	plot(posrel(stind),thrData.thrtp_db(stind),'bo','MarkerFaceColor','b');
# 	yrng = range(ylim);
# 	text(posrel,thrData.thrtp_db+.05*yrng,num2str([1:16]'));
# end;
# title('TP Threshold  vs  Rel. Position');
#
