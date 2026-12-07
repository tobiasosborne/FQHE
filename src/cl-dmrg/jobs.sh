#!/usr/bin/env bash
# Heavy-job entry point for node cl-dmrg:  bin/heavy cl-dmrg-<name> <GB> <threads> -- src/cl-dmrg/jobs.sh <name>
# Each job runs checkpointed iDMRG configurations in sequence (walltime per config); rerunning a
# job resumes from scratch/cl-dmrg/ckpt/. Coulomb, LLL, zero thickness unless stated; mu = screening
# of the q_y = 0 line (H2 in nodes/cl-dmrg.md), extrapolated to 0 from the mu pairs.
set -uo pipefail
cd "$(dirname "$0")/../.."
R="julia --project=. src/cl-dmrg/run_idmrg.jl"
case "$1" in
  n13a)  # nu=1/3, small L, two mu values (mu dependence)
    $R p=1 q=3 L=8  root=100 chis=100,200 mu=0.1  label=nu13_L8_mu0.1  walltime=700
    $R p=1 q=3 L=8  root=100 chis=100,200 mu=0.05 label=nu13_L8_mu0.05 walltime=800
    $R p=1 q=3 L=10 root=100 chis=100,200,300 mu=0.1  label=nu13_L10_mu0.1  walltime=900
    $R p=1 q=3 L=10 root=100 chis=100,200,300 mu=0.05 label=nu13_L10_mu0.05 walltime=900 ;;
  n13b)
    $R p=1 q=3 L=12 root=100 chis=100,200,400 mu=0.1  label=nu13_L12_mu0.1  walltime=1600
    $R p=1 q=3 L=12 root=100 chis=100,200,400 mu=0.05 label=nu13_L12_mu0.05 walltime=1700 ;;
  n13c)
    $R p=1 q=3 L=14 root=100 chis=150,300,600 mu=0.05 label=nu13_L14_mu0.05 walltime=3300 ;;
  n13d)
    $R p=1 q=3 L=16 root=100 chis=200,400,800 mu=0.05 label=nu13_L16_mu0.05 walltime=3300 ;;
  n13w)  # nu=1/3, square well w = 3 l_B
    $R p=1 q=3 L=10 w=3 root=100 chis=100,200,300 mu=0.05 label=nu13_w3_L10_mu0.05 walltime=1500
    $R p=1 q=3 L=12 w=3 root=100 chis=100,200,400 mu=0.05 label=nu13_w3_L12_mu0.05 walltime=1800 ;;
  n25a)  # nu=2/5, root 10100
    $R p=2 q=5 L=10 root=10100 chis=100,200,300 mu=0.05 label=nu25_L10_mu0.05 walltime=1500
    $R p=2 q=5 L=12 root=10100 chis=100,200,400 mu=0.05 label=nu25_L12_mu0.05 walltime=1800 ;;
  n12a)  # nu=1/2 (CF Fermi liquid; energy only), root 10
    $R p=1 q=2 L=10 root=10 chis=100,200,300 mu=0.05 label=nu12_L10_mu0.05 walltime=1500
    $R p=1 q=2 L=12 root=10 chis=100,200,400 mu=0.05 label=nu12_L12_mu0.05 walltime=1800 ;;
  *) echo "unknown job $1"; exit 2 ;;
esac
