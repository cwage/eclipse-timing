# Stages run serially. Cap the image reductions and use small cutouts.
.NOTPARALLEL:
.DEFAULT_GOAL := check
export PYTHONPATH := $(CURDIR)/src
export PYTHONDONTWRITEBYTECODE := 1
export OPENBLAS_NUM_THREADS := 1
export OMP_NUM_THREADS := 1
export MKL_NUM_THREADS := 1
export MPLBACKEND := Agg
export MPLCONFIGDIR := $(CURDIR)/.cache/mpl
export XDG_CACHE_HOME := $(CURDIR)/.cache
export UV_CACHE_DIR := $(CURDIR)/.cache/uv

VENV ?= $(CURDIR)/.venv
BIN := $(VENV)/bin
PY := $(BIN)/python
CAP ?= systemd-run --user --scope -q -p MemoryMax=20G -p MemorySwapMax=0
STAGES := timing predictions astrometry ground wasp photocentre uncertainty injections spoc spectral_tests rave rave_lines fleming oscillation variation_maps variation_tests variation_transfer physical
COMPARISON := cohort cohort_dips cohort_timing cohort_forecast cohort_check
FOLLOWUP := survey_evidence activity activity_timing activity_transfer activity_control survey_spectra catalogue_orbit hpaur qlp
RECHECK := roberts velocity_clock crosscheck speed speed_tests excess excess_pixels excess_control season114
RECHECK += visibility visibility_local visibility_shape visibility_profile
RECHECK += line_power line_width line_simulation line_templates gaia_width gaia_profiles profile_timing
RECHECK += comparison_profiles
RECHECK += profile_archives component_check profile_influence broad_visits
RECHECK += profile_predictions
RECHECK += inner_scale inner_motion inner_delay profile_forward early early_checks
HI_STAGES := hi_archive hi_first hi_constant hi_tess hi_compare hi_history hi_inject
HI_STAGES += hi_k2_test hi_k2_cadence hi_k2_position hi_lamost hi_leverage hi_transfer hi_wise_test hi_wise_clocks
HI_STAGES += hi_wave hi_wave_validation hi_flash hi_flash_position hi_flash_screen
HI_STAGES += hi_flash_tess hi_flash_reductions hi_wave_dates hi_drift hi_wave_pairs
HI_STAGES += hi_mrs hi_mrs_data hi_mrs_relative hi_mrs_profile hi_mrs_search hi_rvs_search
HI_STAGES += hi_rvs_controls hi_mrs_controls hi_mrs_field hi_mrs_response hi_mrs_injection
HI_STAGES += hi_halpha hi_halpha_checks hi_halpha_lrs hi_halpha_transfer
HI_STAGES += hi_sed hi_shape hi_conditional hi_broadening hi_epochs hi_secondary
HI_STAGES += hi_north_plan hi_rvs_validate hi_rvs_shapes hi_north_control hi_north_test
HI_STAGES += hi_north_simulate hi_north_alignment hi_north_hydrogen
HI_STAGES += hi_slow hi_slow_fit hi_slow_dates hi_slow_iron hi_slow_period hi_slow_visits
HI_STAGES += hi_rave_plan hi_rave hi_rave_velocity hi_rave_noise hi_rave_control
HI_STAGES += original original_checks original_profiles
HI_STAGES += hi_colours hi_chromatic
HI_STAGES += hi_depth hi_depth_shape hi_depth_inject hi_depth_rebin hi_depth_change
HI_STAGES += hi_wings hi_chord_data hi_chord hi_chord_checks hi_torque hi_dilution
HI_FIGURES := original_figure hi_figure hi_where hi_k2_figure hi_three_figure hi_wise_figure
HI_FIGURES += hi_flash_figure hi_wave_figure hi_viewer hi_mrs_figure hi_halpha_figure hi_shape_figure hi_history_figure hi_north_figure hi_slow_figure hi_rave_figure

.PHONY: hi-fetch hi-extract hi-analysis hi-render
.PHONY: example highlights verify-checkout check-full bundle restore
.PHONY: periods period-fit period-medians period-search period-light period-spectra period-browser

.PHONY: setup check test style analysis render reproduce fetch extract verify verify-raw score replay notes portable browser

setup:
	uv sync --locked

style:
	$(BIN)/ruff check src tests tools
	$(BIN)/ruff format --check src tests tools
	$(BIN)/mypy src tests tools

test:
	$(PY) -m pytest -q

verify:
	$(PY) tools/inventory.py verify

verify-checkout:
	$(PY) tools/inventory.py verify --checkout

verify-raw:
	$(PY) tools/inventory.py verify --raw

notes:
	$(PY) tools/notes.py

check: style verify-checkout test notes

check-full: verify check

example:
	@$(PY) tools/time_eclipses.py data/derived/original-light.csv --period-days 0.7985752 --epoch 2460937.0814024 --width-min 68

highlights:
	$(PY) tools/highlights.py

# Only period-light needs the replay archive. The timing fit reads just events.csv.
periods:
	@$(PY) tools/periods.py

period-medians:
	$(PY) -m eclipsetiming.free_medians

period-fit: period-medians
	$(PY) -m eclipsetiming.free_period
	$(PY) -m eclipsetiming.free_window
	$(PY) -m eclipsetiming.free_kepler
	$(PY) -m eclipsetiming.free_shape

period-search: period-fit
	$(PY) -m eclipsetiming.free_compare
	$(PY) -m eclipsetiming.free_archive

period-light:
	$(PY) -m eclipsetiming.free_light

period-spectra:
	$(PY) -m eclipsetiming.free_spectra

bundle: verify
	$(PY) -m tools.bundle build

restore:
	$(PY) -m tools.bundle restore
	$(MAKE) verify

portable: check-full
	$(CAP) $(PY) tools/portable.py --replay

period-browser:
	node --check src/eclipsetiming/free_viewer.js
	$(CAP) uv run --no-project --python $(PY) tools/check_free_viewer.py

browser: period-browser
	node --check src/eclipsetiming/viewer.js
	$(CAP) uv run --no-project --python $(PY) tools/check_viewer.py
	node --check src/eclipsetiming/hi_viewer.js
	$(CAP) uv run --no-project --python $(PY) tools/check_bursts.py

analysis:
	@set -eu; for stage in $(STAGES); do echo "== $$stage =="; $(PY) -um "eclipsetiming.$$stage"; done
	$(PY) -m eclipsetiming.variation_maps --motion
	@set -eu; for stage in $(COMPARISON); do echo "== $$stage =="; $(PY) -um "eclipsetiming.$$stage"; done
	$(PY) -m eclipsetiming.cohort_dips --relaxed
	$(PY) -m eclipsetiming.cohort_timing --relaxed
	$(PY) -m eclipsetiming.cohort_forecast --extra
	$(PY) -m eclipsetiming.cohort_check --extra
	$(PY) -m eclipsetiming.infrared
	$(PY) -m eclipsetiming.infrared --score
	@set -eu; for stage in $(FOLLOWUP); do echo "== $$stage =="; $(PY) -um "eclipsetiming.$$stage"; done
	@set -eu; for stage in $(RECHECK); do echo "== $$stage =="; $(PY) -um "eclipsetiming.$$stage"; done
	$(MAKE) hi-analysis
	$(MAKE) period-search
	$(MAKE) period-light
	$(MAKE) period-spectra

hi-analysis:
	@set -eu; for stage in $(HI_STAGES); do echo "== $$stage =="; $(CAP) $(PY) -um "eclipsetiming.$$stage"; done

render:
	$(PY) -m eclipsetiming.figures
	$(PY) -m eclipsetiming.fleming --figure
	$(PY) -m eclipsetiming.variation_figure
	$(PY) -m eclipsetiming.survey_figure
	$(PY) -m eclipsetiming.hpaur_figure
	$(PY) -m eclipsetiming.qlp_figure
	$(PY) -m eclipsetiming.interval_figure
	$(PY) -m eclipsetiming.excess_figure
	$(PY) -m eclipsetiming.visibility_figure
	$(PY) -m eclipsetiming.line_figure
	$(PY) -m eclipsetiming.transfer_figure
	$(PY) -m eclipsetiming.flags_figure
	$(PY) -m eclipsetiming.early_figure
	$(PY) -m eclipsetiming.free_figure
	$(CAP) $(PY) -m eclipsetiming.viewer
	$(MAKE) hi-render

hi-render:
	@set -eu; for stage in $(HI_FIGURES); do echo "== $$stage =="; $(CAP) $(PY) -um "eclipsetiming.$$stage"; done

reproduce: analysis render check-full

replay: verify
	$(PY) tools/replay.py

fetch:
	$(PY) -um eclipsetiming.parents --fetch
	$(PY) -um eclipsetiming.parents
	$(PY) -um eclipsetiming.fetch
	$(PY) -um eclipsetiming.spoc --fetch
	$(PY) -um eclipsetiming.cohort_fetch --metadata --spectroscopy --fetch
	$(PY) -um eclipsetiming.cohort_pixels --fetch
	$(PY) -um eclipsetiming.cohort_pixels --extra --fetch
	$(PY) -um eclipsetiming.survey_data --fetch
	$(PY) -um eclipsetiming.survey_spectra --fetch
	$(PY) -um eclipsetiming.infrared --dates
	$(PY) -um eclipsetiming.infrared --visits
	$(PY) -um eclipsetiming.catalogue_orbit --prepare
	$(PY) -um eclipsetiming.prior --fetch
	$(PY) -um eclipsetiming.qlp --fetch
	$(PY) -um eclipsetiming.archives --fetch
	$(PY) -um eclipsetiming.roberts_data --fetch
	$(MAKE) hi-fetch

hi-fetch:
	$(PY) -um eclipsetiming.hi_other --vizier --older
	$(PY) -um eclipsetiming.hi_lamost --fetch
	$(CAP) $(PY) -um eclipsetiming.hi_k2 --fetch
	$(PY) -um eclipsetiming.hi_wise --fetch
	$(PY) -um eclipsetiming.hi_batch daily
	$(CAP) $(PY) -um eclipsetiming.hi_catalogue --fetch
	$(CAP) $(PY) -um eclipsetiming.hi_flash_data --fetch
	$(PY) -um eclipsetiming.hi_movers --fetch
	$(CAP) $(PY) -um eclipsetiming.hi_flash_tess_data --fetch
	$(PY) -um eclipsetiming.hi_mrs --fetch
	$(PY) -um eclipsetiming.hi_mrs --prepare
	$(CAP) $(PY) -um eclipsetiming.hi_mrs_field --fetch
	$(CAP) $(PY) -um eclipsetiming.hi_mrs_models --fetch
	$(CAP) $(PY) -um eclipsetiming.hi_sed_data --fetch
	$(CAP) $(PY) -um eclipsetiming.hi_surveys --fetch
	$(CAP) $(PY) -um eclipsetiming.hi_north_plan --fetch
	$(CAP) $(PY) -um eclipsetiming.hi_north_data --fetch
	$(CAP) $(PY) -um eclipsetiming.hi_hot --fetch
	$(CAP) $(PY) -um eclipsetiming.hi_outer_grid --fetch
	$(CAP) $(PY) -um eclipsetiming.hi_kovalev --fetch
	$(CAP) $(PY) -um eclipsetiming.hi_doubles --fetch
	$(CAP) $(PY) -um eclipsetiming.hi_colour_data --fetch
	$(CAP) $(PY) -um eclipsetiming.hi_colour_epochs --fetch
	$(CAP) $(PY) -um eclipsetiming.hi_zgr --fetch
	$(CAP) $(PY) -um eclipsetiming.hi_dust --fetch

extract:
	$(PY) -um eclipsetiming.parents
	$(CAP) $(PY) -um eclipsetiming.tess
	$(CAP) $(PY) -um eclipsetiming.frames
	$(CAP) $(PY) -um eclipsetiming.fields
	$(PY) -m eclipsetiming.astrometry --prepare
	$(PY) -m eclipsetiming.gaia_width --prepare
	$(PY) -m eclipsetiming.broad_visits --prepare
	$(PY) -m eclipsetiming.ground --prepare
	$(PY) -m eclipsetiming.photocentre --prepare
	$(PY) -m eclipsetiming.rave_lines --prepare
	$(PY) -m eclipsetiming.spoc --prepare
	$(CAP) $(PY) -um eclipsetiming.variation_maps --prepare
	$(CAP) $(PY) -um eclipsetiming.variation_maps --prepare --motion
	$(PY) -um eclipsetiming.cohort_fetch --metadata --spectroscopy --prepare
	$(CAP) $(PY) -um eclipsetiming.cohort_pixels --prepare
	$(CAP) $(PY) -um eclipsetiming.cohort_pixels --extra --prepare
	$(PY) -um eclipsetiming.survey_data --prepare
	$(PY) -um eclipsetiming.survey_spectra --prepare
	$(PY) -um eclipsetiming.comparison_profiles --prepare
	$(PY) -um eclipsetiming.infrared --dates --offline
	$(PY) -um eclipsetiming.infrared --visits --offline
	$(PY) -um eclipsetiming.catalogue_orbit --prepare --offline
	$(PY) -um eclipsetiming.prior
	$(CAP) $(PY) -um eclipsetiming.activity --prepare
	$(CAP) $(PY) -um eclipsetiming.hpaur --prepare
	$(CAP) $(PY) -um eclipsetiming.qlp --prepare
	$(PY) -um eclipsetiming.archives
	$(PY) -um eclipsetiming.roberts_data
	$(CAP) $(PY) -um eclipsetiming.excess_pixels --prepare
	$(PY) -um eclipsetiming.excess_control --prepare
	$(MAKE) hi-extract

# Run after base extraction. The full-detector injection comparison needs
# just four visits and the velocity ephemeris. Keep its result for replay.
hi-extract:
	$(PY) -um eclipsetiming.hi_catalogue
	$(PY) -um eclipsetiming.hi_other --prepare
	$(PY) -um eclipsetiming.hi_lamost --prepare
	$(CAP) $(PY) -um eclipsetiming.hi_k2 --prepare
	$(PY) -um eclipsetiming.hi_wise
	$(CAP) $(PY) -um eclipsetiming.hi_tess --prepare
	$(CAP) $(PY) -um eclipsetiming.hi_flash_data
	$(PY) -um eclipsetiming.hi_movers
	$(CAP) $(PY) -um eclipsetiming.hi_flash_tess_data
	$(CAP) $(PY) -um eclipsetiming.hi_flash_reductions --prepare
	$(CAP) $(PY) -um eclipsetiming.hi_archive --prepare
	$(PY) -um eclipsetiming.fleming
	$(CAP) $(PY) -um eclipsetiming.hi_archive A08 A16 A26 B08
	$(CAP) $(PY) -um eclipsetiming.hi_inject --raw
	$(PY) -um eclipsetiming.hi_mrs --prepare
	$(CAP) $(PY) -um eclipsetiming.hi_mrs_data --prepare
	$(CAP) $(PY) -um eclipsetiming.hi_mrs_models
	$(CAP) $(PY) -um eclipsetiming.hi_mrs_field --prepare
	$(PY) -um eclipsetiming.hi_sed_data
	$(CAP) $(PY) -um eclipsetiming.hi_sed --prepare
	$(CAP) $(PY) -um eclipsetiming.hi_surveys
	$(CAP) $(PY) -um eclipsetiming.hi_north_plan --prepare
	$(CAP) $(PY) -um eclipsetiming.hi_north_data
	$(CAP) $(PY) -um eclipsetiming.hi_hot
	$(CAP) $(PY) -um eclipsetiming.hi_outer_grid
	$(CAP) $(PY) -um eclipsetiming.hi_kovalev
	$(CAP) $(PY) -um eclipsetiming.hi_doubles
	$(CAP) $(PY) -um eclipsetiming.hi_colour_data
	$(CAP) $(PY) -um eclipsetiming.hi_colour_epochs
	$(CAP) $(PY) -um eclipsetiming.hi_zgr
	$(CAP) $(PY) -um eclipsetiming.hi_reddening
	$(CAP) $(PY) -um eclipsetiming.hi_depth_data
	$(CAP) $(PY) -um eclipsetiming.hi_depth_qlp

# Run explicitly after a planned sector has been observed and archived.
score:
	$(CAP) $(PY) -m eclipsetiming.score $(SECTOR) --download
