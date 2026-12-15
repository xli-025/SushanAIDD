# Model and runtime settings for the natural-language route

This file records the settings of the LLM-assisted input layer as implemented in
`npflow_agent.py`. It supplements the code and the measured parser evaluation.

## Recorded settings

| Item | Value | Source |
|---|---|---|
| Model tag | `qwen3.5:latest` by default; overridable with `NPFLOW_MODEL` | `npflow_agent.py` (`MODEL`) |
| Model digest | `8c4aa48fab9eb850a9490d04da1457e04e4afa159609cece13ccc8414a75cec3` | `ollama list` / Ollama API on the deployment host |
| Architecture | `gemma4`, 31.3B parameters | `ollama show qwen3.5:latest` |
| Quantization | `Q4_K_M` | `ollama show qwen3.5:latest` |
| Context length | 262,144 tokens | `ollama show qwen3.5:latest` |
| Embedding length | 5,376 | `ollama show qwen3.5:latest` |
| Model defaults | temperature 1, top_k 64, top_p 0.95 | `ollama show qwen3.5:latest` |
| Serving endpoint | `http://localhost:11434/v1/chat/completions` (Ollama OpenAI-compatible API) | `npflow_agent.py` (`OLLAMA_URL`) |
| Evaluation endpoint | `http://127.0.0.1:11434/api/chat` with `think: false` | parser evaluation harness |
| Temperature | 0.1 (client request); model default is 1 | request payload |
| Maximum output tokens | 1,000 | request payload |
| Request timeout | 120 s | `urllib.request.urlopen(..., timeout=120)` |
| Ollama version | 0.20.7 | `ollama --version` |
| License | Apache 2.0 | `ollama show qwen3.5:latest` |
| Prompt | reproduced below | `npflow_agent.py` |
| Host allocation | 12 cores / 24 threads, no memory cap (web interface resource label); the manuscript run used 24 CPU threads | web application template; Section 3.9 |

The evaluation endpoint disables the model's reasoning trace (`think: false`) so that
the returned `message.content` is the JSON object being scored. The production client
uses the OpenAI-compatible endpoint; the same model returns the JSON object there for
the same prompt, but the reasoning trace is not scored.

## Not recorded in the repository

The following deployment-level values were not captured for the archived manuscript run:

- peak memory and per-stage CPU utilization (the archived run records total wall time only).

## Scope

The language model is used only when a natural-language request cannot be resolved from
validated structured fields. The web form's explicit-mode submission bypasses the model.
The measured parser evaluation is reported separately; it is not a claim about the
scientific ranking, docking, or reverse-design modules.

## Prompt used for parameter extraction

The prompt is an f-string in `npflow_agent.py`; `{user_input}` below marks the user text.

```text

用户输入："{user_input}"

⚠️ 先移除用户输入中的语气词和动词前缀："跑"、"跑个"、"跑一下"、"帮我跑"、"用"、"做"、"分析"、"研究" ——这些不是药名。

⚠️ 复方识别：用户可能用逗号、顿号、"和"连接多味药，例如"黄芪、当归、赤芍"→ herbs:["黄芪","当归","赤芍"]。单味药也用 herbs 数组，长度=1。

疾病缩写展开：
- VaD → vascular dementia
- AD → Alzheimer's disease
- PD → Parkinson's disease
- CVD → cardiovascular disease
- NAFLD → non-alcoholic fatty liver disease
- HCC → hepatocellular carcinoma
- IBD → inflammatory bowel disease
- UC → ulcerative colitis
- RA → rheumatoid arthritis
- CAD → coronary artery disease
- T2DM → type 2 diabetes mellitus

中文疾病直接翻译为英文医学术语，例如：
- 感冒/流感 → influenza
- 普通感冒 → common cold
- 肝病/肝毒性 → hepatotoxicity / liver disease
- 冠心病 → coronary artery disease
- 糖尿病 → diabetes mellitus

其他常见中文也请翻译为英文医学术语。

返回格式：
{"herbs": ["药1","药2"], "compound": null, "disease": "疾病英文全称", "mode": "full", "extra_targets": [], "extra_ligands": [], "ph": 7.4}

ph: 对接 pH 值，默认 7.4。用户提到特定 pH 时才改，如"pH=2.0"、"pH 5.5"、"胃内pH=2"→2.0。
  没有明确说 pH 则始终填 7.4。必须是数字不是字符串。

extra_targets: 用户提到要额外加的靶点/蛋白/基因名（如 PKL、PIK3CA、EGFR），始终大写。用户说"蛋白名"、"靶点名"、"target"、"protein"都归入 extra_targets。没有则为[]。
extra_ligands: 用户提到要额外加的配体/小分子/化合物名（如 aspirin、quercetin），保留用户输入名称。没有则为[]。

mode 规则（严格遵守！）：
- "network"         → 用户说"只跑网药"、"只要网药"、"网药就够了"
- "network+docking"  → 用户说"不跑反向设计"、"不要反向设计"、"到对接为止"、"跑网药和对接"、"跑网药加分子对接"
- "docking"          → 用户说"只跑对接"
- "docking+reverse"  → 用户说"跑对接和反向"
- "reverse"          → 用户说"只跑反向"
- "full"             → 用户完全没限制，或只说"跑全流程"

⚠️ 关键：用户提到"不跑反向设计"、"不要反向" → 必须是 "network+docking"，不是 "full"！
```
