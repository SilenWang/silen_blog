---
title: "My AI Infrastructure: After DeepSeek Raised Prices, I Built a Workspace That Doesn't Depend on Its API"
categories: AI
date: 2026-12-27 20:30:00
tags:
  - AI
  - DeepSeek
  - Gateway
  - Self-hosted
  - Local deployment
  - Pitfalls
  - Multica
---

> One thing first: I started this post at the end of August and only got it out at the end of December, four months in total. Not just laziness. Every time I was about to publish, something in the draft had changed again: a middleware torn out, a runtime deleted and then put back, an agent sent off because it stopped updating, a gateway layer swapped, a browser stuffed into the container, and the 12 GB card under my desk moved from a single slot to four slots at 128K. Infrastructure posts can only be snapshots, so what follows is the late-December snapshot. Everything I wrote about in the past tense is still here; I didn't go back and pretend I had it figured out from day one.

My day-to-day work is multi-model and multi-agent: several agents running in parallel on different projects, with a pile of model vendors behind them. Getting that to be both stable and cheap cannot be held together by patching config files here and there. So after this DeepSeek price hike I flipped the question: instead of working out how to spend a little less, I built my own infrastructure, so that any one vendor failing (price hike, lag, protocol change, bad afternoon) costs me one leg, not the whole house.

<!-- more -->

## What the infrastructure has to handle

I came down to five things, and each of them maps to a problem I have actually run into.

**1. Agent runtime.** My work machine loses power and loses network, and when it does, half-finished tasks are gone. Agents are my main workforce now, and I can't tie that workforce to a laptop that might trip a breaker. Tasks have to land on a board, get picked up by a runtime, and run inside a container; if the machine dies, the task is still waiting in the queue. For this layer I use {% post_link Multica-AI原生的任务管理平台 [Multica] %} — I wrote about the idea {% post_link 开源平替Claude_Managed_Agents的Multica到底是什么 [here] %}, my daily-use complaints are {% post_link AI工具使用体验与吐槽-Multica-MiniMax-Google-One-Gemini [here] %}, and the runtime itself is a container I built.

**2. Stable vendors at an acceptable price.** Don't put all the eggs in one basket. The price hike is one problem; the more common one is "this vendor is laggy today". Every token-plan vendor has its own bad days and rate-limit days, so it is multiple vendors, multiple accounts, and whoever is healthy gets the traffic. The selection and cost logic (including the "sweetest tier" paradox at each vendor) is covered in {% post_link Omniroute-DeepSeek涨价后-一个Key管起所有Token-Plan [the previous post] %}, the price war background is in {% post_link DeepSeek-永久降价-大模型价格战的新玩法 [this one] %}, and my usage volume is {% post_link 三个月Token消耗暴涨13倍-我的AI工作流演变记录 [here] %}.

**3. The agent protocol layer.** This is the most underrated piece. Third-party token vendors only sell you inference; they don't care about protocols. Codex speaks OpenAI's responses, Claude Code speaks Anthropic's messages, opencode wants both. The dialects don't line up, so I have to own a gateway that translates.

**4. An MCP gateway.** Not built yet, but on the list. The more tools an agent can reach the better, but tools cost something to manage: dozens of MCP servers' configs, auth and versions scattered across every agent's config will get out of hand eventually, so I want one more layer that gathers tools and manages them centrally. There are two routes for tool reuse, skills and MCP, and I lean toward MCP: it is reuse at the protocol level, works across agents by nature, while a skill is more like one agent's private asset.

**5. My own compute.** The first four all come back to "how do I buy cheap, stable tokens". There is another route: put the model under my desk, one 12 GB card, one open model that is good enough. It doesn't fix speed or the ceiling on ability, but when every vendor raises prices at once, lags at once, or the network is simply gone, it is the only layer that still answers, because what I pay is electricity and disk.

Put the five together and the common thread is clear: runtime, vendors, protocol, tools, plus my own compute. Every layer has to be mine; vendors are only the outermost replaceable skin.

## One exception: the research workbench doesn't follow this

The five points above are the rules I set for myself, but there is one workbench I deliberately kept out of them: Claude Science.

I use it for {% post_link Claude-Science-的好处与不完善之处 [research] %}, and I {% post_link 把Claude-Science装进Docker容器 [put it in a Docker container] %}, with an API Bridge underneath that swaps the backend to DeepSeek's official API in Anthropic-compatible mode, so I don't need an Anthropic key. It is a separate thing from the infrastructure above, not part of Multica, and it doesn't share the runtime.

Why the exception? Because research needs immediate interaction more than other work. Writing code, running batch jobs, tidying data can all be thrown onto the board and collected later, and an agent working for twenty minutes without me is fine. But looking at a plot, changing one parameter, seeing the result and deciding the next step — in that loop I have to be present, and every extra wait breaks the thread.

So I still use Claude Science directly instead of turning it into another agent task. And because of that, it is the one corner of the whole setup that connects to no third-party token vendor at all. Not an oversight; I didn't dare. The three things I need happen to all be available from the official API.

- Multiple protocols: it speaks the Anthropic dialect, and the official API has a compatibility mode for exactly that. The Bridge in the container only adapts protocols; it touches neither routing nor quota.
- Vision: reading images is everyday work in research, and I configured a separate vision-fallback environment variable so there is something to catch it when the main model can't see.
- Web access: literature searches and page fetches depend on it, and third-party vendors generally don't give you network tools.

So this workbench became a living fossil of the first-generation setup: multi-protocol, vision and web access all wired straight to the official API through environment variables in the container config, with routing, quota and concurrency simply not handled — the whole point was one less layer of uncertainty. The cost is real too: its config has nothing in common with the main chain, and the same model name has to be maintained in two places.

There is a whole set of side pitfalls around it, only loosely related to the main line; a few that stuck. To get it running in a container I wrote a small Go launcher: multiple forwarding targets in a config file with interactive selection at startup, a configurable command, and it runs without the container too. Turning on GPU passthrough broke every language kernel in the container, and it took tracing through proc mounts and device mapping to sort out ({% post_link 容器内用opencode修复GPU直通 [this post] %}). Chinese text in Python and R plots came out as tofu boxes and needed its own font fix. The most absurd one: that forwarding program got deleted by Windows as a virus. A small Go binary I compiled myself, unsigned, and every antivirus has its own imagination; in the end I had to look into code signing.

That exception has been moving back lately. I have been researching how to expose Claude Science as an MCP service or a tool to Codex and other agents; following the structure of this container I am also planning an Open-Science container; and I put together a list of life-science and bioinformatics skills and MCP tools, with the idea of opening a separate space for research tasks.

The thing I deliberately left outside the infrastructure because it needs immediate interaction is being pulled back in by the MCP line. Which means the boundary of an exception isn't something you can get right at the start: once the tool layer is mature enough to turn a "UI" into a "tool", an application that requires a human in the room also becomes something an agent can call.

## The pitfalls on each layer

### Runtime

When I built the runtime container, a few things were settled on day one: agents don't run as root, so a separate user was created inside; the runtime's state directory and the agents' config directories are mounted outside the container, otherwise every rebuild means filling in the model-provider settings again; and dependencies all go through {% post_link 终于用pixi搞定了用于自动构建的recipe和action [pixi] %} so the container stays reproducible.

Everything after that was tuition.

- **Installing one agent is a campaign of its own.** Today it is Codex CLI and CodeBuddy, tomorrow Claude Code, and then a CLI/TUI tool that switches keys, MCP servers and providers between them. CodeBuddy was later removed because it couldn't skip its login flow; Reasonix was archived in November and torn out of the image in early December; what's left in the container now is opencode, Codex CLI and dsh. The existence of that kind of tool tells you something: the client configs got messy enough to deserve a dedicated manager.
- **Sandbox is a redundant layer inside a container.** An agent with a built-in sandbox assumes a complete system with other things running on it, so the first thing it usually does in a container is turn sandboxing off, or it can't read the files it is supposed to read. The first one I switched off was Reasonix's; after it stopped updating, bubblewrap, which only it used, went out of the image with it. My thinking hasn't changed: the container is the isolation boundary already, and stacking another layer on top isn't safer, it just makes the agent bump into walls. So I made it the default: agents inside the container may access files in the environment without sandbox limits.
- **The same thing has another side, though.** Another agent's sandbox is written to refuse to run when it can't start, and the base image happened to lack bubblewrap. So it couldn't even get a shell, not reduced permissions, the whole shell wouldn't come up, and the platform CLI went with it. One word, two implementations, two failure postures.
- **Images get fat, so they get layered.** It started as one image with everything in it. Then the bioinformatics toolchain wanted in, but not every agent needs it, so it became "base image plus optional layer", decided at compose build time.
- **Containers inside containers.** When an agent needs Docker, the host side has to be configured on purpose; it isn't on by default.
- **Config has to be externalised for real.** The key and URL were hardcoded at first, one vendor only. Later it became a config file that holds several keys and can specify which vendor a given agent uses.
- **Rules have to apply to every agent at once.** I configured a "write the least code" rule plugin, ponytail, for the agents in the container, in the image and the init flow so every new container is born with it; this can't be done by dropping a file into each repo, it drifts sooner or later. Later the scope shrank to Codex only: other agents don't install it and no global rule file is written, the default mode is off, and when I want it I prefix the command with an environment variable. Because there is no interactive way to click through hook confirmation inside the container, the plugin's hook trust hashes are written into Codex's config at startup.
- **A successful build doesn't mean it runs.** After one Codex upgrade, `codex` inside the container failed on startup with a missing optional dependency, `@openai/codex-linux-x64`. npm went through a mirror, the platform package is an optional dependency, the mirror's version index synced before its platform tarball did, and npm silently skipped the dependency. The image built fine and the problem only showed up at runtime. The fix was to send the `@openai` scope to the official registry and add a build-time `codex --version` assertion: if it fails, install the platform package matching the main package's version, and if it still won't start, fail the build.

Protocol pass-through problems also surface here. Running dsh against v4 pro, ordinary chat was fine, but entering thinking mode got rejected upstream with "The reasoning_content in the thinking mode must be passed back to the API".

The message is plain: in thinking mode the reasoning content has to be passed back, and this chain wasn't passing it back. Same model, same vendor, different runtime and it breaks. A gateway can't help with that; you go through the request body layer by layer.

Two more things piled onto that line later: the runtime's own upgrade broke plugin compatibility, and when it spawned child processes it scrubbed the environment and wiped the credential the runtime needed, so the agent couldn't even call the platform CLI.

Two weekends of that, and at the time I deleted it from the runtime entirely.

But dsh came back in the end. The bridge fork picked up a compatibility fix for 0.2.2, and it went back into the image at the end of November, this time with a `--probe` self-check before startup and a model list generated dynamically from the gateway's `/v1/models`, so adding a model on the gateway only takes a container restart. The one that got sent off instead was Reasonix, the alternative I had leaned on: archived on November 12, final release v2.61.0, and pulled out of the image along with bubblewrap in early December. One runtime deleted and reinstalled, one agent stopped updating and shown the door: picking things for this layer is never a one-time decision, and both deleting and installing have to leave room to flip back.

The lesson from this layer: a runtime isn't a program, it is a pile of conventions. Every new agent means re-checking where its config lives, what it is allowed to change, and what permissions it assumes.

### Vendors

The three omniroute pitfalls (search interception not working, new vendors' quota not syncing, heavy concurrent tasks disabled by default) are covered in {% post_link Omniroute-DeepSeek涨价后-一个Key管起所有Token-Plan [the Omniroute post] %}, so I won't repeat them here. The real lesson from this layer is that multi-basket costs more to maintain than you expect: more baskets means more glue between them, and the glue itself becomes a new single point.

That prediction came true on the glue itself. The omniroute middleware ended up being torn out of the runtime entirely, upstream consolidated into new-api, falling back to the official API directly when no token is configured. Skipping a layer is tempting, but maintaining two chains always costs more than maintaining one.

More baskets also depend on whether the layer in the middle actually switches baskets. In mid-December a run failed outright with HTTP 402 `insufficient_balance`. The cause: new-api had several upstream channels behind `deepseek-v4.1-flash` for fallback, load balancing sent the request to a channel whose wallet was empty, the gateway didn't fail over to another channel and passed the 402 through, and the platform treated it as a quota error, so the whole run died. Eighteen minutes later it recovered by itself, probably because the channel was dropped or topped up. Not the first time either; October and November both had the same thing. So more baskets don't equal stability: if the gateway's failover isn't set up, one empty wallet can break the whole chain.

### Local deployment

The other thing I did after the price hike was move the model back under my desk. The machine is a Linux box with an RTX 3060 12 GB and 128 GB of RAM, which also runs containers and repos day to day. The idea is simple: the layers above are all about "how to buy", and this one is about "what to do when you can't buy".

By common sense a 12 GB card can't hold a 27B model at Q4, but MoE changes that premise: each token only activates a small subset of experts, so the rest of the expert weights can sit in RAM or even on SSD and be swapped in when needed. The engine I use is Strata, which schedules expert weights by heat across VRAM, RAM and SSD; pixi manages dependencies and tasks, Docker runs the engine, and one compose service holds three sets of model parameters, switched by editing `.env`. The engine itself went from 0.2.27 to 0.2.34, where Qwen4 moved to the main engine and the old `strata-q4-lite` retired; the upgrade means pulling the whole 2.3 GB image again, and the first start migrates the old launch presets, so I backed those up first.

| Model | What 12 GB buys you | What it costs outside VRAM |
|---|---|---|
| Qwen3.8-Flash-Next (`IQ2_XS`, default) | 128K context | 68 GB of weights to download, ~46 GiB resident RAM |
| Qwen4-35B-A3B (`UD-Q4_K_XL`, the 35B in use) | 4 slots at 128K (the model itself goes to 1M) | ~37 GB to download (24.7 GB trunk + 11.5 GB n-gram table + 0.9 GB vision reader), another ~27 GB of local prep, 64 GiB RAM recommended |
| Inkling 2 Mini (`SQ-10`) | 32K (the model itself goes to 1M) | 10.5 GB of weights, 16 GiB RAM and up |

Getting it to "usable" at all is a bit counter-intuitive, honestly. On the 3060, Flash-Next at `IQ2_XS` measured 40 to 46 tok/s decode, around 900 tok/s prefill on a 32K prompt, and about two minutes for the first 128K prefill. That is not "it emits tokens" territory, that is "you can hand it a long document" territory.

Then the pitfalls, everything that the sentence "a 12 GB card can run a large model" doesn't say.

**The bottleneck is RAM and disk, not VRAM.** 12 GB is only the engine's minimum; what decides whether you can boot is the ~46 GiB of resident RAM and the 68 GB of weights. I put the weights on a mechanical disk at first, and every load started at five minutes; on NVMe it takes 20 to 30 seconds, a tenfold difference in feel.

In between I scared myself with a calculation: would loading three or four times a day wear out the SSD? That is mechanical-disk-era intuition. Loading is pure read, write amplification is basically zero, and even counting it the most pessimistic way as if it filled 600 TBW, that is nine years. On this layer the part that most deserves an upgrade is the disk the weights sit on, not the GPU.

**One teller window can now serve four counters, at half speed each.** For a long time a single 12 GB card defaulted to one processing slot, so multiple tasks queued and ran serially: `PARALLEL=2` got walked back to 1, and the log showed `batch_slots=1`. That isn't a misconfiguration; it is the engine doing the arithmetic on VRAM.

In mid-December I changed it to 4 slots at 128K, splitting what used to be a 2-slot 256K KV budget into four: `STRATA_CONTEXT=128k`, `STRATA_PARALLEL=4`, `STRATA_KV=q4_0`, `STRATA_KV_RESIDENT=16384`. The engine start line became `--max-context 131072 --batch 4 --kv q4_0 --kv-resident 16384`, and `/slots` shows four slots at 131072 each. Warmed up, one request measures 63 to 68 tok/s, two aggregate 92 to 94, four aggregate 131 to 132, nearly double the single-request rate; the cost is that each request drops from about 67 to 33, roughly half. Under the old config, four requests arrived in two waves, the last two waiting for the first two; aggregate was around 85. Now four requests finish in the same wave and nobody queues. So the positioning changed too: this route is no longer one person, serial and willing to wait; it can serve several agents at once as long as each is slower, and if I want single-request speed back, set `STRATA_PARALLEL` to 1.

Switching between sessions isn't shared KV either, it is parking and restoring: when a session finishes, its state is parked in host RAM, and when it comes back it is copied into VRAM, about 1.5 seconds at 128K, an order of magnitude faster than re-prefilling. But after the 30-minute idle unload those states are gone, and the next request has to re-read the history.

**I built two services at first and later realised it was waste.** llama.cpp served 35B-A3B on 8080 and Strata served Flash-Next on 8081, two configs and two sets of docs. Then I realised Strata can carry 35B-A3B itself, so it became one service switched by `.env`. The price is that leaving the old container around collides on the port, and that switching has to reuse weights and presets instead of re-downloading. Two baskets turned out to be one basket; this duplicate-first-merge-later detour is one that infrastructure keeps walking.

**Its failures are sneakier than the cloud's.** The 30-minute idle unload is a good design that frees VRAM, but for a stretch the model simply would not come back after an unload: requests returned 503, reporting that the engine had failed to start three times in ten minutes.

The cause had nothing to do with the model. The container gets its GPU through NVIDIA's legacy hook, so the device only lands in the filter rules that exist at creation time, while systemd's own saved device allowlist has no NVIDIA device numbers. Any `systemctl daemon-reload` on the host (snapd's automatic refresh triggers one) rebuilds the filter rules from its own list, and a long-running container loses the GPU.

The symptom: `open` on the device inside the container returns EPERM, `nvidia-smi` reports NVML Unknown Error, and there is not a single line in dmesg or the journal. What made it worse is that a newly created container on the same host was fine, and `docker restart` fixed it, so it looked intermittent.

It took a controlled experiment to pin down: `--gpus all` never lands in DeviceAllow, while explicitly declaring `/dev/nvidiactl`, `/dev/nvidia0` and `/dev/nvidia-uvm` does. The fix was three `devices` lines in compose, then actually running a daemon-reload to verify, the devices still open, `nvidia-smi` works, health checks pass continuously.

To catch that GPU loss I had also put up a sidecar probe container, gpu-watch, which opened the three device nodes every 60 seconds, hit `/health` along the way, and appended the result to a log. In the end I removed it: it duplicated the container's own healthcheck, had no alerting outlet, and during the first model download it produced false alarms that told people to restart the container. Removing it meant folding the three-device probe into the healthcheck. While removing it I hit a small one: when the device list argument was empty the loop never ran and the GPU was declared ok, so "checked nothing" counted as healthy; it took a guard that fails closed on an empty list to stop that.

There was another report later of the model not coming back after an unload. This time I walked the whole chain: the first request after an unload triggers a reload, a cold load takes about 30 seconds, and on failure it retries every 15 seconds up to three times, so one request can stretch past 30 seconds before a 503. But that log had no `engine started` at all, meaning the request never reached Strata; something before the load stage rejected it. Same symptom, and the cause can be somewhere else entirely.

Local-deployment pitfalls mostly don't live in the model; they live in the seam between the container and the host, and they are quiet, with no logs at all, just 503s starting one day.

**Vision is off by default.** In early December an opencode request with an image returned 400, saying the server was started without the vision encoder and to run setup again and pick vision. It turned out the model does support images; this particular start simply hadn't loaded the image reader, because `.env` had `STRATA_VISION=off`. Turning it on downloads a 903 MB `mmproj-BF16.gguf` reader the first time; it runs on the CPU, about a second per image, costs no VRAM, and only then does `/health` report `images: true`. With it off, plain text works perfectly and the first image gets a 400, which is a failure mode that makes it very easy to blame the model.

**Local models still can't carry an agent's daily work.** I tried running tasks through dsh's minimal mode against locally quantized qwen3.8-flash and 27B. The result: a quarter of the way into the conversation it started compacting context over and over, and the task didn't move at all.

I checked the community; it isn't a one-off. Close to ten different users in the dsh repo reported compaction triggering at 25% to 40%. The root cause is that the headroom term in the trigger formula is an absolute number that doesn't scale with the window, and minimal mode drops one layer of tool-output trimming, which amplifies it.

So the conclusion isn't that local models are useless, it is a fairly specific division of labour: lightweight, offline work that doesn't need long context and doesn't have to be right the first time can go local; parallel agents and thirty-step tasks still need the cloud for now.

**The upgrade arithmetic isn't finished.** Moving from a 3060 12G to a 5060 Ti 16G roughly buys 1.25 to 1.5 times single-stream decode and about 2 times prefill; but on an AM4 board a 5060 Ti only runs PCIe 4.0 x8, which drops H2D from about 25 GB/s on the 3060 to 14 GB/s, and a 16G card running 35B-A3B necessarily streams experts, so that link is effectively halved. Multi-slot aggregate throughput doesn't really grow on the 5060 Ti either. The other reason is Basalt, a Strata fork that only supports Blackwell; the 3060 can't run it at all, so trying it needs the new card. A 600W PSU is enough for one 5060 Ti, and a single daisy-chained 8-pin is fine for one card, but a second 3060 isn't advisable. I also looked at Macs: a 24GB Mac mini can run Qwen4-35B-A3B by keeping the 11.5 GB n-gram table on SSD and reading it on demand, and Splash is two to three times faster than llama.cpp, but that is still research, not something I actually work on.

The point of this fifth basket isn't replacing the API, which it can't do — speed and the capability ceiling are right there. The point is a floor: when every vendor raises prices at once, lags at once, or the network drops, the machine under the desk is still on and the runbook is still there. Degraded, but not down.

### Protocol access

This is where I spent the most time and where the most pitfalls are.

Generation one was going straight to the official API. The container config pointed at DeepSeek's official API, Claude Code used Anthropic mode, Codex used OpenAI mode, and vision had its own fallback model. Functionally fine, but base_url was scattered across every agent's config, so each new model in the gateway meant editing every client.

That is still repeating. When upstream ships a model (say `deepseek-v4.1-flash`), registering it in the gateway is only half the job; every client's model list also has to declare whether it accepts image input, because the gateway's `/v1/models` doesn't carry capability fields. dsh and the CLIProxyAPI bridge now generate their model lists from the gateway at startup, so adding a model only takes a container restart; but opencode's modalities, Codex's catalog and dsh's input declarations still each need a line. "This model can see images" should be defined in one place, and in practice three or four places still sync it.

Generation two, omniroute, solved "which vendor" but not "which protocol". It unified vendors into one entry point and one key, which is nice, but it didn't pay any of the protocol debt. It assumes the client and the upstream speak the same dialect, and mine don't.

Generation three died on responses. I moved to new-api hoping for more protocol unity, and it turned out upstream new-api doesn't support OpenAI's responses protocol, which is the only one Codex speaks. No config can get around that; the two protocol stacks don't line up. I complained about this kind of incompatibility in {% post_link API-互不兼容-OpenAI和Anthropic的打印机耗材垄断策略 [the printer-ink monopoly post] %}.

What made it worse is that it fails quietly. The bridge decides whether to turn itself on by probing the upstream at startup: if a direct connection works, there is no need for an extra layer. But new-api answers `POST /v1/responses` with HTTP 400. By common sense 400 means "your request is wrong", so the probe called it inconclusive and skipped the bridge, while Codex kept going direct with responses and every request failed. Only after changing it to "turn the bridge on whenever the response isn't 200" did it settle down, and later, for known upstreams like new-api, I stopped probing at all and always turn the bridge on, probing only for other upstreams. Bad news from the protocol layer often looks like good news: no stack trace, no explicit error, just a layer that should have been on and wasn't.

Generation four adds CLIProxyAPI, purely for protocol translation.

```
Codex → CLIProxyAPI(:8317) → new-api → vendors
```

Its default port is 8317. On the Codex side you define a custom provider in `~/.codex/config.toml`, point `base_url` at it, and set `wire_api` to `responses`, which is Codex's protocol switch and the entire reason this layer exists. Docs are [here](https://help.router-for.me/introduction/quick-start.html). At this point the whole chain looks like this:

```
agents in the container (Codex / opencode / dsh)
   → CLIProxyAPI (protocol translation)
   → new-api (routing and quota, falling back to the official API without a token)
   → vendors
```

It works. The price is that every layer has its own config and defaults, so fault localisation becomes cutting the chain one link at a time. A good part of my debugging time isn't fixing things, it is working out which layer is broken.

The glue breaks by itself too. For a while the proxy on the Codex side returned 503 periodically: fine right after setup, errors after it had been in use for a while, and rebuilding the container bought a few quiet days. What I remembered afterwards wasn't the specific cause, it was that the layer I had just added myself also needs someone watching it.

Vendor conventions change too. In mid-December Command Code announced that from December 23 every Provider API request must carry a `CommandCode-Session-Id` header, or it fails with 400 `session_id_required`; the notice listed the different session headers each client sends, Claude Code, DeepSeek Harness, Codex, opencode. There is no other way around it: the gateway's parameter overrides got eight `copy_header` rules to normalise the different session headers into `CommandCode-Session-Id`, plus one `set_header` fallback that only applies when nothing was sent. That is the protocol layer for you: clients and vendors each take a step forward, and the translation layer in between has to change once more.

bifrost and apisix stayed at the evaluation stage and never went up. I never actually deployed either, so here there is only "why I didn't pick it", no invented war stories. bifrost is a high-performance Go LLM gateway, and performance is exactly the selling point someone at my volume should care about, but what I need — one entry feeding both OpenAI-dialect and Anthropic-dialect clients — is precisely where gateways differ most, and you can't tell from a README; you need real traffic on it. By the time I was evaluating it, omniroute was already carrying daily load, so I never got around to it. apisix is a different species: a general API gateway with AI plugins, meaning I run etcd plus APISIX myself and hand-write routing and plugin config. My setup is one person and a few agents, and deploying a production-grade traffic gateway for a few clients on one machine is a bit like using a cannon on a mosquito.

### MCP gateway

Not built, so no pitfalls, and I won't invent any. It is scheduled late for a reason: the protocol layer above isn't stable yet, and moving the tool layer first would be wasted work. Once this layer settles I will decide whether to build an aggregator or adopt an existing MCP gateway.

Half the tool layer is moving already, part of it is MCP itself. The container ships biomcp, but each agent registers it in its own way: opencode writes `opencode.json`, Codex uses `codex mcp add`, and dsh's multica profile had no registration at all, so dsh sessions couldn't see the biomcp tools. A script was added later to merge `@deepseek-ai/dsh-mcp-client` into dsh's profile, which finally lined the three agents up. The same MCP server has to be written three times in three config formats, which is exactly why I want another layer: an MCP gateway.

I've also shifted a little on "I lean toward MCP over skills" recently. The MCP protocol added a skills extension in the 2026-07-28 revision: a server can ship a skill catalogue over MCP and the client loads it on demand. But that needs four layers to line up, protocol version, server, client implementation and a switch in the host app; miss one and it degrades to an ordinary resource where the client can read `SKILL.md` as text but won't discover or verify it. On the other side, WebMCP lets a web page expose tools straight to an agent, and after asking around, neither dsh nor WorkBuddy supports it officially yet. Skills and MCP may not be an either-or after all; skills might just travel along with the MCP server.

The other half is the browser. Letting agents onto the web, sharing a logged-in browser state, clicking pages, scraping content: the upstream agent browser only ships a macOS package, the Linux side is a community port, and it means stuffing Chrome plus a CDP bridge into the container. It did eventually get connected, at the price of another branch of pitfalls, none of which look like "connecting a browser".

- **Identity gave it away first.** Headless Chrome's UA contains `HeadlessChrome`, and some sites hand you a risk-control page right away. Hiding `navigator.webdriver` does nothing: under `--headless=new` it is already `false`. The real fingerprint is that token in the UA. The fix is to move toward real-browser semantics, headed plus a virtual display, or at least aligning UA, language and timezone with the real environment, rather than piling on more JS fingerprint patches.
- **The font library was empty.** The base image only ships Latin fonts, so Chinese pages screenshot as tofu boxes. Not a CSS problem; the glyphs genuinely aren't there. Fonts have to go into the Dockerfile (`fonts-noto-cjk`); installing them at runtime evaporates on the next rebuild.
- **Having a browser broke something else.** `gh auth login` noticed there was a browser, opened it for device authorisation, and the verification code stopped appearing in the logs. It takes an explicit `BROWSER=false` to send it back to printing a code for me to type.

None of these are about "connecting the browser"; they are about "once the environment gains one more tool, every script that assumed it wasn't there has to be re-reviewed". It is the same problem as the MCP gateway seen from the other side: the value of a tool depends on the agent being able to use it reliably, and reliability depends on somebody maintaining the environment for it.

## Wrapping up

On the protocol layer I spent one weekend and didn't solve it, half of a second weekend before the chain barely worked, and then started working out which layer was broken. It still hasn't reached an endpoint I'd call satisfying. That kind of investment is a luxury in daily work: it produces no business code, it is purely paving for later.

Run the ledger from the other side and it isn't a luxury. I worked it out in {% post_link 对Agent收益的思考 [On the returns from agents] %}: an agent's return depends on whether it can work without interruption. One vendor stall, one price change, one protocol mismatch, and what stops is the entire pipeline. The value of infrastructure is in the days it doesn't need attention: nothing happens, the tasks finish, and you don't even remember fixing a gateway last week.

This setup still isn't elegant: five layers of infrastructure, a four-layer request chain, no single source of truth for config, no cost observability, no health checks. Along the way I tore out omniroute, deleted dsh and put it back, and sent off Reasonix when it stopped updating; removing takes more time than installing. But at least "switch vendor tomorrow" went from rewriting every client's config to changing one line and patching in one protocol translation.

Infrastructure that one weekend couldn't finish, next weekend I keep building. And this post, four months late, is finally out. When I started I thought I was documenting infrastructure that had settled; by the end I realised I was documenting something still changing shape.
