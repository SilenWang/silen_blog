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

This post took almost half a year to finish: I started it at the end of August and didn't get it out until the end of December. It definitely wasn't laziness; things really did change too fast. It fits that line from The Wandering Earth 2: "550C really is too fast."

The original topic was mainly DeepSeek's August price-hike notice. To keep costs down I started looking for unofficial API alternatives, and stepped into a whole series of pits. Somewhere along the way I realised that to use AI steadily and cheaply I had to solve a set of infrastructure problems myself. After that things changed every month, and before I knew it the year was over.

<!-- more -->

## It all starts with DeepSeek's price hike

When I started my new job in May, context-length limits pushed me from MiniMax to DeepSeek V4, and after that I stayed on the official API. It really was cheap: at most it never went over 200 RMB a month, pay-as-you-go, and output was steady.

But the good times didn't last. A few months in, DeepSeek announced a price hike. The increase was large enough that my actual spending doubled. So I started looking for a comprehensive setup that one person could run and that would keep AI working steadily; in other words, my own AI infrastructure.

## The foundation an AI agent needs to work with peace of mind

People need an office, basic equipment, electricity and a network to go to work. The same goes for an AI agent. When it comes to information work, a model's ability is often beyond that of most people, myself included; give it a reasonable, stable environment and let its existing ability show, and in many cases that is enough for the work at hand. So I break it down into three things:

### 1. The office: a runtime environment an agent can use

Most personal agents still run on a personal computer, which means the human and the agent share one machine. In the long run that clearly doesn't work, because I want the agent ready to work at any time, and my personal computer can lose power or lose its network. So the ideal agent runtime has to be on a server; I think that is also why vendors have started offering cloud runtime services.

But since this is my own infrastructure, I'm certainly not buying a service. The multi-agent system I use is the open-source {% post_link Multica-AI原生的任务管理平台 [Multica] %}, so setting it up is simple: I build a [container](https://github.com/SilenWang/multica-opencode-runtime) on my own workstation and connect it to Multica, and that gives the AI an office.

### 2. Basic equipment: tools and network

Tools are the command-line tools that have to exist in the container. An agent's ability leans heavily on the complete command-line toolchain of the Linux ecosystem: whatever the work needs, install it in the container with a package manager, just as a person buys existing tools for the job. Configuring everything from scratch is possible, but it wastes time and money.

Also, because I have bioinformatics analysis work, I need a somewhat specialised handbook or workbench. For the past few months that was Claude Science, but it is a closed tool from Anthropic and hard to automate, so in practice I replaced it with bio-mcp.

Network access is one of those things everyone knows about: easy to say, genuinely troublesome to make work, so I won't go into it here.

### 3. Utilities: stable, cheap tokens

This is where the post started, and it is the most important, messiest and fastest-changing part of all these infrastructure projects. The most basic condition for an AI agent to work is compute and tokens. Price is only one dimension; stability, ease of use, reasonable redundancy and a fallback for the worst case are all practical problems to solve.

#### 3.1 External vendors: cheap token plans

Every token-plan vendor has its bad days and rate-limit days, so it has to be multiple vendors and multiple accounts, and whoever is healthy gets the work. The selection and saving logic (including each vendor's "sweetest tier" paradox) is covered in {% post_link Omniroute-DeepSeek涨价后-一个Key管起所有Token-Plan [the previous post] %}, the price-war background is in {% post_link DeepSeek-永久降价-大模型价格战的新玩法 [this one] %}, and the scale of my usage is {% post_link 三个月Token消耗暴涨13倍-我的AI工作流演变记录 [here] %}. Buying tokens looks like the outermost layer, but it is the easiest one to underestimate.

#### 3.2 Vendor management: New-API

Third-party token vendors only sell you inference; they don't care about protocol. Codex speaks OpenAI's responses, Claude Code speaks Anthropic's messages, opencode wants both. The dialects don't line up, so I have to own a gateway that translates.

Vendors also keep changing, and economically it is best not to be tied to one. But switching vendors frequently brings a lot of trouble downstream: protocols and keys have to switch along with it, and the friction cost in ops time is high, so a dedicated gateway becomes necessary.

The protocol access layer is where I spent the most time and hit the most pitfalls; I went through four generations.

Generation one was going straight to the official API. The container config pointed at DeepSeek's official API, Claude Code used Anthropic mode, Codex used OpenAI mode, and vision had its own fallback model. Functionally fine, but base_url was scattered across every agent's config, so each new model in the gateway meant editing every client.

That is still repeating. When upstream ships a model (say `deepseek-v4.1-flash`), registering it in the gateway is only half the job; every client's model list also has to declare whether it accepts image input, because the gateway's `/v1/models` doesn't carry capability fields. dsh and the CLIProxyAPI bridge now generate their model lists from the gateway at startup, so adding a model only takes a container restart; but opencode's modalities, Codex's catalog and dsh's input declarations still each need a line. "This model can see images" should be defined in one place, and in practice three or four places still sync it.

Generation two, omniroute, solved "which vendor" but not "which protocol". It unified vendors into one entry point and one key, which is nice, but it didn't pay any of the protocol debt. It assumes the client and the upstream speak the same dialect, and mine don't.

Generation three died on responses. I moved to new-api hoping for more protocol unity, and it turned out upstream new-api doesn't support OpenAI's responses protocol, which is the only one Codex speaks. No config can get around that; the two protocol stacks don't line up. I complained about this kind of incompatibility in {% post_link API-互不兼容-OpenAI和Anthropic的打印机耗材垄断策略 [the printer-ink monopoly post] %}.

What made it worse is that it fails quietly. The bridge decides whether to turn itself on by probing the upstream at startup: if a direct connection works, there is no need for an extra layer. But new-api answers `POST /v1/responses` with HTTP 400. By common sense 400 means "your request is wrong", so the probe called it inconclusive and skipped the bridge, while Codex kept going direct with responses and every request failed. Only after changing it to "turn the bridge on whenever the response isn't 200" did it settle down, and later, for known upstreams like new-api, I stopped probing at all and always turn the bridge on, probing only for other upstreams. Bad news from the protocol layer often looks like good news: no stack trace, no explicit error, just a layer that should have been on and wasn't.

Generation four adds CLIProxyAPI, purely for protocol translation.

```
Codex → CLIProxyAPI(:8317) → new-api → vendors
```

Its default port is 8317. On the Codex side you define a custom provider in `~/.codex/config.toml`, point `base_url` at it, and set `wire_api` to `responses`, which is Codex's protocol switch and the entire reason this layer exists; docs are [here](https://help.router-for.me/introduction/quick-start.html).

At this point the whole chain looks like this:

```
agents in the container (Codex / opencode / dsh)
   → CLIProxyAPI (protocol translation)
   → new-api (routing and quota, falling back to the official API without a token)
   → vendors
```

It works. The price is that every layer has its own config and defaults, so fault localisation becomes cutting the chain one link at a time. A good part of my debugging time isn't fixing things, it is working out which layer is broken.

The glue breaks by itself too. For a while the proxy on the Codex side returned 503 periodically: fine right after setup, errors after it had been in use for a while, and rebuilding the container bought a few quiet days. What I remembered afterwards wasn't the specific cause, it was that the layer I had just added myself also needs someone watching it.

Vendor conventions change too. In mid-December Command Code announced that from December 23 every Provider API request must carry a `CommandCode-Session-Id` header, or it fails with 400 `session_id_required`; the notice listed the different session headers each client sends, Claude Code, DeepSeek Harness, Codex, opencode. There is no other way around it: the gateway's parameter overrides got eight `copy_header` rules to normalise the different session headers into `CommandCode-Session-Id`, plus one `set_header` fallback that only applies when nothing was sent. That is the protocol layer for you: clients and vendors each take a step forward, and the translation layer in between has to change once more.

#### 3.3 Our own production line: local deployment

Everything above is ultimately about "how to buy cheap, stable tokens", but all of it depends on external vendors, who can suddenly run out of stock or hike prices like DeepSeek did. If supply is cut off or the cost becomes unacceptable, the work still has to get done, so I need a fallback of my own: local deployment.

That only became possible in the last two or three months. Until recently, locally deployed small and medium models could at best hold a conversation; Qwen3.8-27B changed that, and its arrival marked that consumer graphics cards could run a model that does real work. With Inkling and Qwen4-35B-A3B more recently, the hardware bar dropped further: local models can not only do the work now, they can do it reasonably fast.

The engine I use is Strata, which schedules expert weights by heat across VRAM, RAM and SSD; pixi manages dependencies and tasks, Docker runs the engine, and one compose service holds three sets of model parameters, switched by editing `.env`. The engine itself went from 0.2.27 to 0.2.34, where Qwen4 moved to the main engine and the old `strata-q4-lite` retired; the upgrade means pulling the whole 2.3 GB image again, and the first start migrates the old launch presets, so I backed those up first.

None of this has settled yet. Of the three directions, vendors and local deployment change almost every month; the config I write down today may have to be redone next month. I'll stop the post here and add more when the next change arrives.
