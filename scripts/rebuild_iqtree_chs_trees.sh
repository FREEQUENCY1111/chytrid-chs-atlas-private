#!/usr/bin/env bash
set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
trees_qc_dir="${repo_root}/trees_qc"
input_dir="${trees_qc_dir}/inputs"

mkdir -p "${trees_qc_dir}" "${input_dir}"

sanitize_fasta_headers() {
  local input_fasta="$1"
  local output_fasta="$2"
  awk '
    /^>/ {
      sub(/^>/, "", $0)
      split($0, parts, / /)
      print ">" parts[1]
      next
    }
    {
      print
    }
  ' "${input_fasta}" > "${output_fasta}"
}

sanitize_fasta_headers \
  "/tmp/chs_atlas_build_hmm_v6_final/atlas_phylogeny_run_20260309T150144Z_5c0319db/aligned_cs2_regions/i_ii_iii_cs2.aligned.fasta" \
  "${input_dir}/division1.aligned.fasta"

sanitize_fasta_headers \
  "/Users/romanjavorek/chytrid_chs/todays_deliverables/trees/iv_cs2__v_vii_cs2__v_vii_like_cs2_tree.aligned.fasta" \
  "${input_dir}/division2.aligned.fasta"

sanitize_fasta_headers \
  "/tmp/chs_atlas_build_hmm_v6_final/atlas_phylogeny_run_20260309T150144Z_5c0319db/aligned_cs2_regions/vi_cs2.aligned.fasta" \
  "${input_dir}/division3.aligned.fasta"

sanitize_fasta_headers \
  "/Users/romanjavorek/chytrid_chs/todays_deliverables/trees/endobioticum_only_tree.aligned.fasta" \
  "${input_dir}/endobioticum_only.aligned.fasta"

run_iqtree() {
  local alignment_fasta="$1"
  local prefix="$2"

  conda run -n bioinfo iqtree \
    -s "${alignment_fasta}" \
    --seqtype AA \
    -m MFP \
    -mset LG,WAG,JTT,VT,Blosum62,Dayhoff \
    -mrate G4,I+G4,R4 \
    --ninit 20 \
    --ntop 10 \
    --nstop 50 \
    -alrt 1000 \
    -B 1000 \
    -bnni \
    -T 8 \
    --seed 20260310 \
    --prefix "${prefix}" \
    --redo
}

run_iqtree \
  "${input_dir}/division1.aligned.fasta" \
  "${trees_qc_dir}/division1_iqtree"

run_iqtree \
  "${input_dir}/division2.aligned.fasta" \
  "${trees_qc_dir}/division2_iqtree"

run_iqtree \
  "${input_dir}/division3.aligned.fasta" \
  "${trees_qc_dir}/division3_iqtree"

run_iqtree \
  "${input_dir}/endobioticum_only.aligned.fasta" \
  "${trees_qc_dir}/endobioticum_only_iqtree"
