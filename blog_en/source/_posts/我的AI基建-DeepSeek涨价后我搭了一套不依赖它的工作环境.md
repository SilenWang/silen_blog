---
title: "My AI Infrastructure: After DeepSeek Raised Prices, I Built a Workspace That Doesn't Depend on Its API"
categories: AI
date: 2026-11-29 20:30:00
tags:
  - AI
  - DeepSeek
  - Gateway
  - Omniroute
  - New-API
  - APISIX
  - Bifrost
  - Codex
  - Claude Code
  - Multica
  - MCP
  - Claude-Science
  - Self-hosted
  - Local deployment
  - Strata
  - Qwen
  - RTX3060
  - Quantization
---

> **One thing to get out of the way first**: this post was started at the end of August and is going out at the end of November — three whole months. Not purely laziness: every time I got ready to hit publish, something in the draft had changed again — a middleware torn out, a runtime deleted, a gateway layer swapped, a browser shoved into the container. Infrastructure posts can only really be shipped as snapshots, so this is the late-November snapshot. Everything I wrote about in the past tense stays in, unvarnished — no pretending I had it figured out from day one.

My day-to-day work is heavily multi-model and multi-agent now: several agents running in parallel across different projects, backed by a whole shelf of model vendors. Running a lot of work like this — reliably *and* cheaply — can't be held together with ad-hoc config edits. So after DeepSeek's price hike, instead of spending more effort on "how do I spend less", I flipped the question: **I need my own infrastructure, so that any single vendor failing (price hike, slowdown, protocol change, bad afternoon) costs me one leg, not the whole house.**

<!-- more -->

## What this infrastructure has to provide

Once thought through, the requirement splits into five pieces, each answering a different class of real incidents:

**1. Agent runtime.** My work laptop loses power and network — and when it does, half-finished tasks die with it. Agents have been my main workforce for a long stretch now; parking that workforce on a laptop that can trip a breaker is untenable. Tasks need to live on a board, get claimed by a runtime, and execute in a container independent of my machine — if the machine dies, the task stays in the queue. For this layer I use {% post_link Multica-AI原生的任务管理平台 [Multica] %} (my assessment of the idea is in {% post_link 开源平替Claude_Managed_Agents的Multica到底是什么 [this post] %}, and the daily-use gripes are in {% post_link AI工具使用体验与吐槽-Multica-MiniMax-Google-One-Gemini [this one] %}); the runtime itself is a container I built.

**2. Stable, acceptably-priced model vendors.** No single basket. The price hike is one thing; the everyday problem is "this vendor is lagging today". Every token-plan vendor has its bad days and rate-limit days, so: multiple vendors, multiple accounts, use whoever is healthy. The selection logic and the cost math (including each vendor's "sweetest tier" paradox) are in {% post_link Omniroute-DeepSeek涨价后-一个Key管起所有Token-Plan [the previous post] %}; the price-war backdrop in {% post_link DeepSeek-永久降价-大模型价格战的新玩法 [this one] %}; my usage scale {% post_link 三个月Token消耗暴涨13倍-我的AI工作流演变记录 [here] %}.

**3. The agent protocol layer.** The most underrated piece. Third-party token vendors sell you inference and **do not care about protocols**: Codex speaks OpenAI's `responses`, Claude Code speaks Anthropic's `messages`, opencode wants both. Dialects don't match, so the translation has to happen in a layer I own.

**4. An MCP gateway (not built yet, but planned).** The more tools an agent can reach, the better — but tools have management costs too: dozens of MCP servers' configs, auth, and versions scattered across agent configs will spiral eventually. I want another layer that aggregates and governs tools. There are two routes for tool reuse, skills and MCP; I lean toward MCP — it's protocol-level reuse, naturally portable across agents, while skills feel like one agent's private assets.

**5. My own compute.** The first four all come down to "how do I buy cheap, stable tokens". There is another route: move the model under my own desk — one 12 GB card, one open model that is good enough. It solves neither speed nor the ceiling on capability, but it is the only layer that still answers when every vendor raises prices, stalls, or the network simply goes away — because what you pay for is electricity and disk, not an invoice.

Put together, the trend is clear: my AI infrastructure is not "one gateway project" — **runtime, vendors, protocol, tools, plus a layer of my own compute: five layers, each needing its own owner**, each layer mine, with vendors as the outermost replaceable skin.

## One exception: the research workbench doesn't follow this rule

Those five points are the rules I set for myself — but there is one workbench I deliberately kept outside them: **Claude Science**.

It's {% post_link Claude-Science-的好处与不完善之处 [the workbench I use for research] %}; when I {% post_link 把Claude-Science装进Docker容器 [packed it into a Docker container] %}, a thin API Bridge swapped its backend to DeepSeek's official API in Anthropic-compatible mode, so I never had to hold an Anthropic key. It is **a separate thing** from the infrastructure above: not part of Multica, no shared runtime.

Why the exception? Because **research needs immediate interaction far more than other tasks**. Writing code, running batch jobs, tidying data — those can be "thrown onto the board, come back for the result"; an agent working for twenty minutes without me is fine. But looking at a plot, tweaking one parameter, seeing the result and deciding the next step — in that loop I must be present, and every added wait breaks the thread of thought. So I still use Claude Science directly instead of turning it into another agent task.

For the same reason, this workbench is the one corner of the whole setup that **connects to no third-party token vendor at all**. Not an oversight — a refusal. What I need from it is exactly the three things the official API happens to cover:

- **Multi-protocol**: Claude Science speaks the Anthropic dialect, and the official API happens to have a compatibility mode for it — the Bridge inside the container only adapts protocols, it touches neither routing nor quota.
- **Vision**: reading images is the daily bread of research work, plus I've set a dedicated vision-fallback environment variable, so when the main model can't see there's something underneath to catch it.
- **Web access**: literature lookups and page fetches depend on it, and third-party vendors mostly don't give you network tools at all.

This workbench is thus a living fossil of "generation 1": multi-protocol, vision, web — all **configured straight to the official API via environment variables in the container config**, with no routing, quota, or concurrency concerns, because the whole point is one layer of uncertainty less. The cost is real too: its config shares nothing with the main chain, so the same model name has to be maintained in two places.

Around it sits its own set of pitfalls, unrelated to the main line, just a few memorable ones. To run it in a container I wrote a Go launcher: multiple forwarding targets in a config file with interactive selection at startup, a configurable command, and it can run without the container too. Turning on GPU passthrough turned into its own disaster — pulling NVIDIA's official image killed every language kernel in the container, and the fix ran all the way from suspecting `privileged` being neutered through proc mounts to device mapping ({% post_link 容器内用opencode修复GPU直通 [this post] %}); GPU support ultimately goes through CDI mounts rather than baking CUDA into the image. Chinese text in Python/R plots inside the container rendered as tofu boxes and needed its own font fix. The wildest one: the forwarding program **got flagged as a virus and deleted by Windows** — a small Go binary I compiled myself, unsigned, with every antivirus its own imagination. It ended in researching code signing.

And that "exception" has been drifting back lately. I'm researching how to expose Claude Science as an MCP server, or as a tool, to Codex and other agents; following this container's structure, I'm scoping an Open-Science container; and I've been putting together a list of life-science and bioinformatics skills and MCP tools, with an eye to opening a separate workspace for research tasks.

In other words: the workbench I deliberately left outside the infrastructure because it needs immediate interaction is being pulled back in by the MCP line. The boundary of an exception isn't decided by how I classified things at the start — **once the tool layer matures to the point where a "UI" can become a "tool", an application that requires a human in the loop becomes something an agent can call.**

## The pitfalls in each layer

### Runtime: every new agent means paying the tuition again

Self-building the runtime container, the first day settled the obvious: agents don't run as root, so a separate user was created to execute them; the runtime's state directory and the agents' config directories are bind-mounted outside the container for persistence — otherwise every container rebuild means refilling the model-provider settings; and all dependencies go through {% post_link 终于用pixi搞定了用于自动构建的recipe和action [pixi] %} so the container stays reproducible.

Everything after that was tuition:

- **Installing one agent is a campaign of its own.** Today it's the Codex CLI and CodeBuddy; tomorrow it's Claude Code plus a CLI/TUI utility for switching keys, MCP servers, and providers between several assistants (the very existence of such a tool says something: client configs got messy enough to deserve a dedicated manager).
- **Sandbox features are a redundant layer in a container.** Agents that ship with built-in sandboxing assume a full OS with other things running on it; the first thing to do inside a container is often turning those features off, or they can't even read the files they're meant to read. I eventually got clear on what this actually is: the container *is* the isolation boundary. Stacking a sandbox on top isn't extra safety, it's an agent bumping into walls all day — so I ended up baking that conclusion into a default: inside the container, the agent is allowed to reach files in the environment without a sandbox in the way.
  The reverse of that same lesson bit me later. Another agent's sandbox is written to *refuse to run* when it can't start, and the base image happened to lack `bubblewrap` — so it couldn't get a shell at all. Not "restricted permissions": **the entire shell wouldn't come up**, and the platform CLI went with it. One word — sandbox — is two implementations and two failure modes across two agents. The conventions layer genuinely never finishes.
- **Images get fat, then they get layered.** It started as one general image with everything in it; then the bioinformatics toolchain wanted in, but not every agent needs it, so it became "base image + optional layers", chosen at `compose build` time. Deep into this, "who gets what installed" is itself a configuration.
- **Containers inside containers.** When an agent needs Docker, host-side "Docker-in-Docker" support has to be explicitly configured — it's not on by default.
- **Config has to actually externalise.** Originally the key and URL were hardcoded — one vendor only. Only later did it become a config file that can hold multiple keys and specify which vendor a given agent should use. Small step, but it's the client-side foundation of the whole multi-basket strategy.
- **Rules must apply to all agents at once.** I added a "write the least code" rule plugin for every agent in the container, configured in the image/init flow so each new container grows up with it. Don't underestimate this: agent behaviour rules enforced by each repo adding its own files will drift sooner or later.
- **Protocol pass-through bugs surface on this layer.** Running dsh with v4 pro: ordinary chat works, but entering thinking mode gets rejected upstream — `The reasoning_content in the thinking mode must be passed back to the API`. In thinking mode the reasoning content must be passed back to the API, and this request chain doesn't pass it back. *Same model, same vendor, different runtime — broken.* Gateways can't help here; you inspect request bodies layer by layer. Two more things piled onto that line afterwards: the runtime's own upgrade broke its plugin interface, and its child-process environment scrubbing wiped the credential the platform CLI needed, so the agent couldn't even call the platform. Two weekends later the resolution was to **delete it from the runtime entirely** — saving money with a runtime that's still unstable is a ledger that doesn't balance.

The real lesson of this layer: **a runtime isn't a program, it's a pile of conventions.** Every new agent reconnects the questions "where does its config live, what is it allowed to change, what permissions does it assume".

### Vendors: old pitfalls unfixed, new ones keep coming

omniroute's three pitfalls (search interception not firing, brand-new vendors not syncing quota, heavy concurrent tasks disabled by default) are already covered in {% post_link Omniroute-DeepSeek涨价后-一个Key管起所有Token-Plan [the previous post] %}, so I won't repeat them. The real lesson of this layer: **multi-basket costs more to maintain than expected** — more baskets means more glue between baskets, and the glue itself becomes a new single point of failure. That prediction then came true on the glue: omniroute, the middleware layer itself, was eventually cut out of the runtime altogether, upstream consolidated into new-api, falling back to the official API directly when no token is configured. Skipping a layer is tempting, but maintaining two chains always costs more than maintaining one.

### Local compute: the fifth basket on a 12 GB card

The other thing I did after the price hike was move a model back under my own desk. The machine is a Linux box with an RTX 3060 12 GB and 128 GiB of RAM, which also happens to run containers and repos day to day. The justification is simple: the first four layers all answer "how do I buy", and only this one answers "what do I do when I can't buy".

By common sense a 12 GB card can't even hold a 27B model at Q4 — but MoE changes that premise. Each token activates only a small subset of experts, so the rest of the expert weights can live in RAM or even on SSD and be swapped in on demand. The engine is Strata (expert weights are scheduled by heat across VRAM / RAM / SSD); pixi manages dependencies and tasks, Docker runs the engine, and one compose service holds three sets of model parameters, switched by editing `.env`:

| Model | What 12 GB buys you | What it costs outside VRAM |
|---|---|---|
| Qwen3.8-Flash-Next (`IQ2_XS`, default) | 128K context | 68 GB of weights to download, ~46 GiB resident RAM |
| Qwen3.6-35B-A3B (`UD-Q4_K_XL`) | 32K (128K if there's headroom) | 22.9 GB of weights, 32 GiB RAM and up |
| Inkling 2 Mini (`SQ-10`) | 32K (the model itself goes to 1M) | 10.5 GB of weights, 16 GiB RAM and up |

That it reaches "usable" at all is a bit counter-intuitive: on the 3060, Flash-Next at `IQ2_XS` measured 40–46 tok/s decode, ~900 tok/s prefill on a 32K prompt (about two minutes for the first 128K prefill). That isn't "it emits tokens" territory, that's "you can hand it a long document" territory. Then come the pitfalls — everything the sentence "a 12 GB card can run a large model" doesn't say:

- **The bottleneck isn't VRAM, it's RAM and disk.** 12 GB is merely the engine's floor; what decides whether you can boot at all is the ~46 GiB of resident RAM and the 68 GB of weights. I first put the weights on a mechanical disk and every load started at five minutes; moved to NVMe it's 20–30 seconds — more than a tenfold difference in feel. I also scared myself with a side calculation: would loading three or four times a day wear out the SSD? That's mechanical-disk-era intuition — loading is pure read, write amplification is effectively zero, and even computed the most pessimistic way (as if it were writing a full 600 TBW) it lasts nine years, well past the warranty. **The part that most needs upgrading on this layer is never the GPU; it's the disk the weights sit on.**
- **One card is one teller window.** A single 12 GB card defaults to one processing slot, so multiple tasks queue and run serially. That isn't a misconfiguration — it's the engine doing arithmetic on VRAM: `PARALLEL=2` gets walked back to 1, and the log shows `batch_slots=1`. Nor is switching between sessions shared KV: it's parking and restoring — when a session finishes, its state is parked in host RAM, and when it comes back it's copied into VRAM (about 1.5 s at 128K), an order of magnitude faster than re-prefilling. But **after the 30-minute idle unload, all of that state is gone**, and the next request re-reads the history from scratch. So the honest role for this route is "one person, serial, willing to wait" — not "multiple agents in parallel".
- **I built two services at first, and later found it was waste.** Initially llama.cpp served 35B-A3B on 8080 while Strata served Flash-Next on 8081 — two configs, two sets of docs. Later I realised Strata can carry 35B-A3B itself, so it collapsed into a single service switched via `.env`; the price was that leaving the old container around collides on the port, and that switches have to reuse weights and presets instead of re-downloading. **Two baskets turned out to be one basket.** That "duplicate first, merge later" detour is one infrastructure keeps walking.
- **Its failures are quieter than the cloud's.** The 30-minute idle unload is a good design (it frees VRAM), but for a stretch the model could not be brought back up after an unload: requests returned 503, reporting that the engine had failed to start three times in ten minutes. The cause had nothing to do with the model — the container gets its GPU through NVIDIA's legacy hook, so the device is only written into the filter rules that exist at creation time, while systemd's own device allowlist doesn't contain the NVIDIA device numbers. Any `systemctl daemon-reload` on the host (snapd's automatic refresh triggers one) rebuilds the filter rules from its own list, and a long-running container loses the GPU: `open` on the device inside the container returns `EPERM`, `nvidia-smi` reports `NVML Unknown Error`, and there is not a single line in dmesg or the journal. What made it worse is that a newly created container on the same host was perfectly fine, and `docker restart` fixed it — so it looked like an intermittent fault. It took a controlled experiment to pin down: `--gpus all` never lands in `DeviceAllow`, while explicitly declaring `/dev/nvidiactl`, `/dev/nvidia0`, `/dev/nvidia-uvm` does. The fix was three `devices` lines in the compose file, then actually running a `daemon-reload` to verify — the devices still open, `nvidia-smi` is fine, health checks pass continuously. **Local-deployment pitfalls mostly don't live in the model; they live in the seam between the container and the host, and they're silent — no logs at all, just 503s starting one day.**
- **Local models still can't carry an agent's daily work.** I tried running tasks through dsh's minimal mode against locally quantized qwen3.8-flash / 27B, and the result was that a quarter of the way into the conversation it started compacting context over and over while the task went nowhere. Checking the community showed this isn't a one-off (close to ten different users in the dsh repo reported compaction triggering at 25%–40%), and the root cause is that the `headroom` term in the trigger formula is an absolute number that doesn't scale with the window — minimal mode removes one layer of tool-output trimming and makes it worse. The conclusion isn't "local models are useless", it's a fairly specific division of labour: **they're fine for lightweight, offline work that doesn't need long context and doesn't have to get it right in one pass; parallel agents and thirty-step tasks still belong in the cloud for now.**

So the point of the fifth basket isn't to replace the API — it can't, both the speed and the capability ceiling are right there. The point is a floor: when every vendor raises prices at once, stalls at once, or the network drops, the machine under the desk is still on and the runbook is still there. Degraded, but not down. Build infrastructure long enough and you find the expensive part was never the bill — it's not having a Plan B.

### The protocol layer: the one a weekend couldn't fix

This is where I spent the most time and where this article has its most pitfalls. In detail:

**Generation 1: direct to the official API.** Container config pointed straight at DeepSeek's official API — Claude Code via Anthropic mode, Codex via OpenAI mode, plus a separately configured vision fallback model. Functionally fine. But base_url was scattered across every agent's config, and each new model in the gateway meant editing every client one by one — and that is still happening today: when upstream ships a model (say `deepseek-v4.1-flash`), registering it in the gateway is only half the job; every client's model list then has to declare again whether it takes image input. **"This model can see" should be defined in exactly one place; in practice it's five.** That isn't a historical artefact either: a few days before writing this, upstream shipped a new model and I did the whole routine again — register it in the gateway once, then declare "supports image input" again in every agent's settings. At one point I did a big flip: all traffic back to the official API, default model switched to a vision experimental build (keeping the stable-looking name in the UI). The day I counted how many places that touched — that's when I decided not to live like that anymore.

**Generation 2 (omniroute) solved "which vendor" but not "which protocol".** It unified vendors into one entry point and one key — genuinely nice — but left the protocol debt untouched: it assumes client and upstream speak the same dialect, and mine don't.

**Generation 3 died on `responses`.** I moved to new-api expecting more thorough protocol unification; it turns out upstream new-api doesn't support OpenAI's `responses` protocol — and Codex speaks precisely that. Configure the direct address locally, and the request simply isn't supported. No config workaround: the two protocol stacks don't overlap. (This incompatibility is an industry-wide tax — I ranted about it in {% post_link API-互不兼容-OpenAI和Anthropic的打印机耗材垄断策略 [the printer-ink monopoly post] %}.)

What made it worse is that it **fails quietly**. The bridge decides whether to enable itself by probing upstream at startup: if I can connect directly, there's no need for an extra translation layer. But new-api answers `POST /v1/responses` with HTTP 400 — and by common sense a 400 means "your request is malformed", so the probe filed it as inconclusive and skipped the bridge; meanwhile Codex kept going direct with `responses`, so every request failed. Only after changing it to "enable the bridge whenever the answer isn't 200" did it stabilise. **Bad news in the protocol layer often looks like good news**: no stack trace, no explicit error, just a layer that should have been on and wasn't.

**Generation 4: add CLIProxyAPI purely to translate.**

```
Codex → CLIProxyAPI(:8317) → new-api → vendors
```

Its default port is 8317. On the Codex side you define a custom provider in `~/.codex/config.toml`, point `base_url` at it, and set `wire_api = "responses"` — that last one is Codex's protocol switch and the entire reason this layer exists. [Docs here](https://help.router-for.me/introduction/quick-start.html). My full chain now:

```
agents in the container (Codex / Claude Code / opencode / Reasonix / codebuddy)
   → CLIProxyAPI (protocol translation)
   → new-api (routing and quota, falling back to the official API when no token is set)
   → vendors
```

It works. The price: **every layer has its own config and its own defaults, so fault localization became "cut the chain layer by layer" elimination**. A good share of my debugging time wasn't fixing problems — it was establishing *which layer* was broken.

And this glue breaks on its own too. For a stretch, the proxy program on the Codex side returned 503 periodically: fine right after setup, then errors once it had been in use for a while, and rebuilding the container bought a few quiet days. What I remembered afterwards wasn't the specific cause but the pattern — the layer I just added myself also needs someone watching it. **Every layer stacked on means one more thing that fails periodically.**

**bifrost and apisix: evaluated, never deployed.** Full disclosure — I never actually ran either, so there are no invented war stories here, only why I didn't ship them. bifrost is a high-performance Go LLM gateway, and performance is exactly what someone burning my volume should care about; but the capability I actually need — one entry feeding both OpenAI-style and Anthropic-style clients — is precisely where gateways differ most, and you can't tell from a README. You need your own traffic on it. When I evaluated it, omniroute was already carrying daily load, so the evaluation stayed an evaluation. apisix is a different species: a general-purpose API gateway with AI capabilities as plugins, meaning you run etcd plus APISIX yourself and hand-write routing and plugin config. My scenario is one person and a handful of agents on one machine; a gateway designed for production traffic is a cannon for a mosquito.

### MCP gateway: not built, so no pitfalls

I won't invent what doesn't exist. This layer sits last on purpose: **with the protocol layer still unstable, moving the tool layer first is wasted effort.** Once the gateway settles, I'll decide between building my own aggregator and adopting an off-the-shelf MCP gateway.

Half of the tool layer is moving already, though, and it isn't called MCP: it's the browser. The upstream agent-oriented browser ships as a macOS app only, and the Linux side is a community port that means stuffing extra Chrome and a CDP bridge into the container. It did eventually get wired up — and grew its own branch of pitfalls, none of which are really about "wiring up a browser":

- **Identity gave it away first.** Headless Chrome's UA carries a `HeadlessChrome` token, and some sites hand you a risk-control page on sight. Hiding `navigator.webdriver` does nothing — under `--headless=new` it's already `false`; the tell is that UA token. The fix is to move toward the upstream "it's a real browser" semantics (headed plus a virtual display, or at minimum aligning UA, language and timezone with the real environment), not to keep piling on JS fingerprint patches.
- **The font library was empty.** The base image only carries Latin fonts, so Chinese pages screenshot as rows of tofu boxes — not a CSS problem, the glyphs genuinely aren't there. Fonts have to go into the Dockerfile (`fonts-noto-cjk`); anything installed at runtime evaporates on the next container rebuild.
- **Having a browser in the container broke something else.** `gh auth login` noticed a browser, opened it for the device-authorisation flow, and the verification code stopped appearing in the logs. It takes an explicit `BROWSER=false` to send it back to printing a code for me to type in.

None of these belong to "connecting the browser" — they belong to "once the environment gains a tool, every script that assumed it wasn't there has to be re-reviewed". It's the same problem as the MCP gateway seen from the other side: **a tool's value depends on the agent being able to use it reliably, and reliability means somebody maintains the environment for it.**

## Infrastructure is hard — and it's the only way to keep work moving

The protocol layer above: I spent one weekend on it and didn't solve it. Half of a second weekend more, and the chain barely worked — then began "which layer is broken" debugging. Even now it hasn't reached a finish line I'd call satisfying. This kind of investment is a luxury in daily work: it produces zero business code, pure paving for future work.

But run the other ledger. I computed agent ROI seriously in {% post_link 对Agent收益的思考 [this post] %}: an agent's value hinges on running *uninterrupted*. One vendor slowdown, one price change, one protocol mismatch — and the whole pipeline stops. **The value of infrastructure shows up precisely in the days you don't notice it**: nothing happens, tasks finish, and you forget you were debugging a gateway last week.

The current setup is still far from elegant: five layers of infrastructure, a four-layer request chain, no single source of truth for config, zero cost observability, no health checks. Two layers went back out the door along the way — one middleware, one runtime still in its unstable phase — and removing takes more time than installing. But "swap vendors tomorrow" went from "rewrite every client's config" to "change one line, maybe patch one protocol translation".

Infrastructure that one weekend couldn't finish — next weekend, keep building. As for this post: three months late, but it's finally out. When I started it I thought I was documenting infrastructure that had settled; by the end I realised I was documenting something still changing shape.
