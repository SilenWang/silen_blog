---
title: "My AI Infrastructure"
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

This post took almost half a year: started in late August, published in late December. Not simply laziness; things changed too fast, which fits that line from The Wandering Earth 2: "550C really is too fast."

At first I was only reacting to DeepSeek's August price hike, looking for unofficial APIs to cut costs, and stepped into one pit after another. Later I understood: to use AI steadily and cheaply, I had to build the infrastructure myself. After that things changed every month, and before I knew it the year was over.

<!-- more -->

## It all starts with DeepSeek's price hike

When I joined my new job in May, context-length limits pushed me from MiniMax to DeepSeek V4, and I stayed on the official API. It was genuinely cheap: never more than 200 RMB a month, pay-as-you-go, with steady output.

Then the good times ended. A few months in, DeepSeek announced a price hike that doubled my actual spending. So I started looking for a one-person setup that could keep AI working steadily: my own AI infrastructure.

## The foundation an AI agent needs to work with peace of mind

People need an office, equipment, power and a network to work; an AI agent is no different. Models' information work often surpasses most people, myself included; give them a stable, sensible environment and their ability shows, which is enough for much of today's work. That breaks down into three things:

### 1. The office: a runtime environment for agents

Most personal agents still run on a personal computer, sharing the machine with their human. That doesn't hold up: I want the agent ready to work at any time, while a personal computer loses power and network. The ideal runtime belongs on a server, which is probably why vendors started selling cloud runtimes.

But this is my own infrastructure, so I won't buy a service. I use the open-source {% post_link Multica-AI原生的任务管理平台 [Multica] %}, which makes it easy: build a [container](https://github.com/SilenWang/multica-opencode-runtime) on my workstation, connect it to Multica, and the AI has an office.

### 2. Basic equipment: tools and network

Tools mean the command-line tools inside the container. An agent's ability leans heavily on the Linux ecosystem: install whatever the work needs with a package manager, as a person buys the right tool for the job. Building everything from source is possible, just slower and more expensive.

I also do bioinformatics analysis, so I need a more specialised workbench. For months that was Claude Science, but it is a closed tool from Anthropic and hard to automate, so I switched to bio-mcp.

Network I'll skip, but search deserves its own note. With third-party APIs, search was always awkward: most vendors sell inference and give you no web or search tools. So I installed egolite-linux, a community Linux port of ego-lite, letting the agent search and scrape through a real browser; later, moving to DeepSeek's official API together with their official search API finally made it easy, since their search API is cheap.

### 3. Utilities: stable, cheap tokens

This is where the post began, and the most important, messiest, fastest-changing part. An agent's basic requirement is compute and tokens; price is only one dimension. Stability, ease of use, reasonable redundancy and a fallback all matter.

#### 3.1 External vendors: cheap token plans

Every token-plan vendor has bad days and rate limits, so I use multiple vendors and accounts, whoever works. The selection and saving logic (including the "sweetest tier" paradox) is in {% post_link Omniroute-DeepSeek涨价后-一个Key管起所有Token-Plan [the previous post] %}; the price-war background is in {% post_link DeepSeek-永久降价-大模型价格战的新玩法 [this one] %}; my usage scale is {% post_link 三个月Token消耗暴涨13倍-我的AI工作流演变记录 [here] %}. Buying tokens looks like the outermost layer, but it is the easiest to underestimate.

#### 3.2 Vendor management: New-API

Third-party vendors sell inference, not protocol. Codex speaks OpenAI's responses, Claude Code speaks Anthropic's messages, opencode wants both; the dialects don't line up, so I add a gateway that translates.

Vendors change too, and economically I shouldn't be tied to one; but switching often creates downstream work, swapping protocols and keys, with high ops friction. A dedicated gateway is therefore necessary.

The protocol layer took the most time and pitfalls, and went through four generations.

Generation one was direct to the official API: Claude Code in Anthropic mode, Codex in OpenAI mode, a separate fallback model for images. It worked, but base_url was scattered across every agent's config, so each new gateway model meant editing every client.

That is still true. When upstream ships a model (say `deepseek-v4.1-flash`), registering it in the gateway is only half the job; each client's list must also declare whether it accepts images, because the gateway's `/v1/models` carries no capability fields. dsh and CLIProxyAPI now generate their lists from the gateway at startup, so a new model needs only a container restart; but opencode's modalities, Codex's catalog and dsh's input still each need a line. "Can it see images" should live in one place, and three or four still sync it.

Generation two, omniroute, solved "which vendor" but not "which protocol". The unified entry and key were neat, but the protocol debt remained: it assumes client and upstream share a dialect, and mine don't.

Generation three died on responses. I moved to new-api to unify protocols, but it doesn't support OpenAI's responses, the only one Codex speaks. No config fixes that; the two stacks don't line up. I complained about it in {% post_link API-互不兼容-OpenAI和Anthropic的打印机耗材垄断策略 [the printer-ink monopoly post] %}.

What made it worse was how quietly it failed. The bridge probes the upstream at startup and skips itself if a direct connection works; new-api answers `POST /v1/responses` with HTTP 400, which common sense reads as "bad request", so the probe called it inconclusive and skipped the bridge, and Codex kept failing on direct responses. Only "enable the bridge on anything but 200" settled it; later, for known upstreams like new-api, I stopped probing and always enable it. Bad news in the protocol layer often looks like good news: no stack trace, no error, just a layer that should have been on.

Generation four adds CLIProxyAPI for protocol translation.

```
Codex → CLIProxyAPI(:8317) → new-api → vendors
```

Port 8317. On the Codex side, define a custom provider in `~/.codex/config.toml`, point `base_url` at it and set `wire_api` to `responses`; that is the whole reason this layer exists. Docs are [here](https://help.router-for.me/introduction/quick-start.html).

At this point the full chain looks like this:

```
agents in the container (Codex / opencode / dsh)
   → CLIProxyAPI (protocol translation)
   → new-api (routing and quota, falling back to the official API without a token)
   → vendors
```

This isn't the end, either: vendor conventions keep moving. In mid-December Command Code announced that from December 23 every Provider API request must carry `CommandCode-Session-Id`, or fail with 400 `session_id_required`; the notice listed the session headers of Claude Code, DeepSeek Harness, Codex and opencode. The only fix was gateway parameter overrides: eight `copy_header` rules normalise the different headers into `CommandCode-Session-Id`, plus one `set_header` fallback used only when none was sent. That is the protocol layer: clients and vendors each move, and the translator in between follows.

#### 3.3 Our own production line: local deployment

Everything above is still about buying cheap, stable tokens, but it relies on external vendors that can run short or raise prices. If supply is cut or costs become unacceptable, the work still has to happen, so I need my own fallback: local deployment.

That only became possible in the last two or three months. Local small and medium models used to only hold conversations; Qwen3.8-27B changed that, showing consumer cards can run models that do real work. Inkling and Qwen4-35B-A3B then lowered the hardware bar further: local models can not only work, they can work fairly fast.

I use Strata, which schedules expert weights by heat across VRAM, RAM and SSD; pixi manages dependencies and tasks, Docker runs the engine, and one compose service holds three model parameter sets, switched by editing `.env`. The engine went from 0.2.27 to 0.2.34, where Qwen4 moved to the main engine and the old `strata-q4-lite` retired; the upgrade pulls the whole 2.3 GB image again and migrates old presets on first start, so I back them up first.

None of this has settled. Of the three directions, vendors and local deployment change almost monthly; today's config may need redoing next month. I'll stop here and add more when the next change lands.
