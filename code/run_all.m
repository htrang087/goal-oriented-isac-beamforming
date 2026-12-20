function run_all()
%RUN_ALL Regenerate every result and figure (several hours on 8 cores; see README for single steps).
test_sanity; test_identities; test_final; run_zhao; run_sweeps(20); run_separation(20); run_main(20); run_free(20); run_unequal(20); run_tradeoff(20);
run_mismatch(200); run_mle(1000); run_mle_channels(1000); run_mle_channels(1000,-5); run_mle_channels(1000,-10); prepare_loss; check_prices;
run_convergence; run_beampattern; delete(gcp('nocreate')); run_scaling; run_timing; summarise; make_figures; make_figures([],'slides'); demo_requirement;
end
