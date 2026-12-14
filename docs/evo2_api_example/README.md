# Evo2-40B API request/response examples

## Legacy example (archived run, generation mode)

`legacy_generate_request_SMPDL3A.json` and `legacy_generate_response_SMPDL3A.json` are
the **real, unedited** request and response logged for the SMPDL3A promoter in
`runs/RUN_20260105_190148/` (files `09_evo2_requests/SMPDL3A.json` and
`10_evo2_responses/SMPDL3A.json`). The API key is sent in the HTTP `Authorization`
header and does not appear in either file.

- Endpoint: `POST https://health.api.nvidia.com/v1/biology/arc/evo2-40b/generate`
- Request: the 2,049 bp promoter sequence, `num_tokens: 128`, `top_k: 1`, `enable_sampled_probs: true`
- Response: `sequence` is 128 **newly generated** bases. `sampled_probs` holds the
  probabilities of those generated bases, and `elapsed_ms` is the call time.
- The archived score table (`11_evo2_scores/score_table.tsv`) row for SMPDL3A is
  `mean_score = 0.70631`, `min_score = 0.36512` and `log_mean_score = -0.36695` over `n = 128`.
  These are summaries of the generated tokens.

This is **not** the quantity the manuscript defines. The manuscript defines teacher-forced
ln p(s_i | s_<i) over the submitted sequence. It is kept as the record of how the archived
run was produced.

## Current method (teacher forcing, manuscript Eq 1-2)

`pipeline/scoring.py` sends `{"sequence": <window>, "output_layers": ["unembed"]}` to
`.../evo2-40b/forward`. It reads the logits at every position, applies a log-softmax
over the vocabulary and takes ln p of each submitted base given the preceding bases.
Every request and response is logged by `Evo2Client` (`<tag>.request.json`,
`<tag>.response.json` and `<tag>.logprobs.npz`).

No forward-endpoint example is included yet, because none has been run. The first real
call made by `analysis/02_score_variants.py --execute` (or by pipeline step 8) writes one
under its `evo2_logs/` directory. Copy that pair here once the endpoint and response
format have been confirmed against the NVIDIA documentation.
