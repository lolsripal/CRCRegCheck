import os
import requests
import numpy as np

def score_sequence(seq, evo2_base_url, api_key_env):
    api_key = os.environ.get(api_key_env)
    if not api_key:
        raise RuntimeError(f"Missing API key env var: {api_key_env}")

    headers = {
        "Authorization": f"Bearer {api_key}",
        "Content-Type": "application/json"
    }

    payload = {
        "sequence": seq,
        "num_tokens": 128,
        "top_k": 1,
        "enable_sampled_probs": True
    }

    url = evo2_base_url.rstrip("/") + "/generate"
    r = requests.post(url, headers=headers, json=payload, timeout=120)
    r.raise_for_status()

    j = r.json()
    probs = j.get("sampled_probs")
    if not probs:
        raise ValueError("No sampled_probs returned")

    arr = np.asarray(probs, dtype=float)
    return float(arr.mean())
