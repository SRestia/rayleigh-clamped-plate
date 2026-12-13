# 审稿意见 v2：rigidity.tex（定理 2）及 rayleigh.tex 改动

**结论：闭合无缺口。**（只有几处"小"级的表述和出处建议，没有"严重"或"可修"级的数学问题。）

审稿对象：rigidity.tex 全文；rayleigh.tex 的摘要、引言范围段、148–162 行（𝓘(F*)≥0 的新理由）；finite.tex 和 gradient.tex 中严格不等式 0<g<1 的来源；audit/overlap.py、audit/barriers.py、logs/overlap.txt、verification/overlap.md、verification/rigidity.md。
v1 的比较定理（定理 1）按约定视为已给定。

---

## 一、问题清单

1. **【小】严格不等式 0<g<1 在被引用的章节里没有明写。** rigidity.tex:94–97 引用 finite.tex 和 gradient.tex 来支撑 0<g<1。
   - finite.tex:43–44 只写了"positivity gives (eq:zero-signs)"，而 eq:zero-signs 只要求 |g|≤1。
   - 严格性确实能从 finite.tex:36（g=f t P N_*/(Z_* H_*)，各因子为正）、finite.tex:41（(log g)'=G_*/(r Z_* N_* H_*)>0）和 finite.tex:43（g→1）推出，但要读者自己拼。
   - gradient.tex:16–17 和 147 已明说"increases strictly from zero to one"，没有问题。
   - 建议：在 finite.tex:44 后补一句："In fact g is strictly increasing on (0,k) with g→1 at k, hence 0<g<1 there; Section 6 uses this." 这样引用就有明确落点。

2. **【小】(3)⇒(2) 没有明写球的体积等于 |Ω|。** 见 rigidity.tex:202–208。
   - 定理 (2) 要求"ball of volume |Ω|"。证明里已经得到 |E|=0，所以 |B|=|Ω| 成立，只是没写出来。
   - 建议在第 203 行后补 "hence |B|=|Ω|"。

3. **【小】"the ball is unique" 只在 (1)⇒(2) 的方向里顺带证明。** 见 rigidity.tex:29 和 134。
   - 从 (2) 或 (3) 出发时，唯一性要靠 |B∖Ω|=0 加"几乎处处相同的球是同一个球"，这一步没有单独写。
   - 建议补一句：(2) 和 (3) 都给出 |BΔΩ|=0，因此球唯一。

4. **【小】(2)⇒(3) 的逼近函数要取实值。** 见 rigidity.tex:191。
   - 容量的定义要求实值检验函数。如果 H²₀ 按复值闭包理解，应注明取逼近函数的实部（ψ 是实的，取实部不影响收敛）。

5. **【小】rayleigh.tex:157 的措辞。** "inner boundary flux tends to zero since L=O(r)" 无害，但不精确。
   - 由于 L/r 是偶解析函数，L e_r v² = (L/r) x v² 在原点光滑，根本没有内边界。
   - 可改为"L e_r = (L/r)x is smooth at the origin"。

6. **【小，出处】** 我通过 arXiv 摘要页核对了两篇引文：
   - Suragan 2611.11250 的摘要写明 "characterize equality up to sets of zero Sobolev capacity"。
   - DSZ 2611.29957 的摘要写明 "characterize equality in the volume inequality"。
   - 因此第 36–37 行的署名方向正确，正文在逻辑上也不依赖这两篇：容量定义全文自给，ψ/(cw) 乘子的论证也自给。
   - 没核对的部分：两文的正文；第 5–6 行"capacity convention of [Sur, §5.2]"是否与本文定义逐字一致；n=2、3 时 Nadirashvili 和 Ashbaugh–Benguria 是否已刻画等号情形。
   - 建议在定理后点明"n=4,5 的等号刻画已见于 [Sur, DSZ]（针对其更强的同域比较）"，不要只放在 Contributions 一段里。

---

## 二、已核内容及方法

### rigidity.tex 逐步手推

- **连通性（43–49 行）**
  - 分成两块后，每块都是非空开集，体积严格变小。
  - 检验函数 φ 限制到每一块后仍是 C_c^∞：supp φ∩Ω₁ 是紧集中的闭子集。
  - 由定理 1 得 Γ₁ ≥ min(c₁,c₂) > 1，严格成立。分离只需要两块，所以有无穷多个分支也没关系。
  - 正确。

- **极小元存在（52–59 行）**
  - Plancherel 给出 H² 有界。
  - Hölder 给出 ∫_{Ω∖B_M}U² ≤ ‖U‖_q² |Ω∖B_M|^{1−2/q}。
  - 局部 Rellich 紧性加对角线子列得到 L² 强收敛；H²₀ 是闭子空间，因而弱闭；再用下半连续。
  - 对无界、有限测度的 Ω 正确。

- **Euler–Lagrange 与解析性（59–66 行）**
  - 验证了 Δ_{x,t}[(U+ΔU)cos t]=0 和 Δ_{x,t}[(U−ΔU)eᵗ]=0。
  - 对 ψ(x)χ(t) 配对得到 t 的连续函数，在 t=0 处取值，得 U=(h₁+h₂)(·,0)/2，是实解析的。
  - 正确。

- **保留平方项（68–98 行）**
  - 对任意实 V∈C_c^∞(Ω)，local.tex:147 的逐点不等式成立。
  - 在 D 上 V=U>0、P>0，所以差值不小于 local.tex:189 的三个平方项，权重 (1−g², 2−g², 1) 正好对应。
  - 我核了展开式：F²·2L(η·e−y)=2LfgP(ξ−AP)，F²|η−ye|²=g²((ξ−AP)²+|ζ|²)，与 local.tex:166、180 一致。
  - ∫𝒟≤0 对任意实 C_c^∞ 检验函数成立（local.tex:138–143）。
  - 𝓘(F_V)≥0 成立，因为 supp F_V ⊂ supp V ⊂ Ω，且 |Ω|=|B_k|。
  - 关于 V_j：U 解析，所以 χU∈C_c^∞(Ω)；V_j−U=(1−χ)(U_j−U)→0（H² 范数）；左边 → Γ₁−1 = 0。
  - D̄ 紧且 U/P∈[c₁,c₂]⊂(0,∞)，所以 ρ 落在 (0,k) 的紧子集里，逐点严格即可。
  - 正确。

- **中心（101–116 行）**
  - 手推了 ∇P=D²U·e=PAe，De=ΠD²U/P=−Π/ρ，∇(U/P)=(1−sA)e=s'(ρ)∇ρ，从而 ∇ρ=−e。
  - (D(ρe))_{ij}=−e_ie_j−Π_{ij}，所以 D(x+ρe)=0。
  - ∇log u(|x−a|)=(−p/u)(x−a)/ρ=e/s(ρ)。
  - s 的可逆性：s'<0（finite.tex 中的 H_*>0，以及 gradient.tex:59），s 从 +∞（r→0）单调降到 0（r→k），是 (0,k)→(0,∞) 的解析双射。
  - n=1 时 Π=0，e 在区间上为常数，结论成立。
  - 我用 sympy 在 n=3 符号验证了径向剖面满足 D²u(|x−a|)=P(Ae⊗e−Π/r)（脚本在 scratchpad 的 center.py，差为零矩阵），说明符号约定一致。

- **填满球（119–137 行）**
  - u 是 r² 的整函数，延拓不受 r=k 截断。
  - h=U/(cw)∈H¹_loc(B)∩L^∞，取值 {0,1}，所以 ∇h=0。
  - 由此得 |B∖Ω|=0；体积相等加 Ω 开，得 Ω⊂B。
  - 复极小元的实部、虚部分别是极小元。
  - 正确。

- **(2) 的证明及 Lipschitz 推论（139–146 行）**
  - (ψ/(cw))·U_j ∈ C_c^∞(Ω)，H² 收敛到 ψ·1_Ω = ψ（几乎处处）。
  - Lipschitz 情形：Ω 在 B 中稠密，缺点必在边界上，边界另一侧的开集与 B 的交有正测度，矛盾。
  - 正确。

- **精确截断（157–186 行）**
  - F≥|h|，且 ‖F‖≤2‖h‖。
  - v=(1−Δ)⁻¹F 是 Schwartz 函数。用极小值原理得 v≥|φ|。
  - 散度恒等式与 J ≤ (2+√n)‖D²v‖ J^{1/2}：已核，用到 |Δv|≤√n|D²v|。
  - θ''(v) 的支集在 1+v≤2 内，所以 ‖θ''(v)∇v⊗∇v‖₂ ≤ 2‖θ''‖_∞ J^{1/2}。
  - η 紧支、光滑，在 K 附近恒为 1。
  - 正确。我也确认了这一步确有必要：直接取 θ(φ) 需要 ∇φ∈L⁴，而 n≥5 时 H² 不保证这一点。

- **紧穷竭（189–200 行）**
  - 有限子覆盖上，非负截断函数之和在开邻域上 ≥1，范数 ≤ε。
  - 文中的容量约定只要求紧集，不需要可数次可加性。
  - 正确。

- **(3)⇒(2)（202–209 行）**
  - E∩supp ψ 是紧集（E 在 B 中相对闭）。
  - ψ(1−η_j)∈C_c^∞(Ω)，H² 收敛到 ψ。
  - |E|=0：L² 项给出每个紧子集测度为零，再用内正则性。
  - 正确。

- **点缺陷（211–219 行）**
  - 尺度换算 3^{(2d−n)j} 正确。
  - n=4 时第 j 个截断的 Hessian 支集在 [3^{-j}, 2·3^{-j}] 内，且 2/3<1，所以两两不交；平均后 Hessian 平方范数为 O(1/N)。
  - n≤3 时由嵌入 H²⊂C⁰ 排除任何非空洞。
  - 正确。

### rayleigh.tex 148–162 行（新理由）

- 切线下界：H(y)−2Ly = mCL−L' = −mL/r−L'，得到 𝒲 ≥ −(L'+mL/r)v²+2L|v||∇v|。
- 并且 −div(L e_r v²) = −L'v² − (m/r)Lv² − 2Lv∂_r v ≤ 上式右端（因为 L>0）。
- v∈C_c^∞(B_k) 在 ∂B_k 附近为零，奇异系数 L~1/δ 不进入任何积分；向量场 C¹ 且紧支，散度积分为零。
- 𝓘 在 H¹ 中强连续（|𝒲|≤C(a²+|ξ|²)），F*∈H¹₀(B_k)。
- 新增句子正确，确实避开了奇异迹。

### 严格性 0<g<1（第 3 项任务）

- **n ≤ 1500**：
  - finite.tex:36 给出 g=f tP N_*/(Z_* H_*)。f=exp(·)>0；t>0；P、Z_*、N_*、H_* 在 0<z≤1（即 0≤r<k）上严格为正。
  - (log g)' = G_*/(r Z_* N_* H_*)，G_* 被认证为严格正。
  - g→1 = 1+O(δ²)。
  - 由此 g 在 (0,k) 上严格递增并以 1 为上确界，所以 0<g<1。n=1、2 同样在证书之内。
- **n ≥ 6（用于 n ≥ 1500）**：
  - gradient.tex:127 给出 g>0；ℛ>0 的各步均为严格不等式；g→1。
- **端点**：r=0（g→0）和 r=k（g→1）都不需要，因为 D 上的 ρ 落在 (0,k) 的紧子集内。
- **独立数值检验**：我另写了一个 mpmath 脚本（60 位精度，Bessel 闭式，Gauss–Legendre 积分求 f，与作者代码不共享任何部分）。
  - 覆盖 n=1,2,3,4,5,6,7,20,100，取 r/k=0.001…0.999 共 7 个点。
  - g 都在 (0,1) 内并单调递增，例如 n=1 时 g 从 0.0018 增到 0.9999993；1−g 的量级为 O(δ²)。
  - 脚本：C:\Users\S\AppData\Local\Temp\claude\s\431203851930\scratchpad\gcheck.py

### 审计脚本

- `python -P -B audit/barriers.py`（sympy 1.14.0）：通过。
- `python -P -B audit/overlap.py`（python-flint 0.9.0）：输出与 logs/overlap.txt 逐字相同。
- 这两个脚本只是单点（n=1500，t=2）和恒等式检查，本身不构成严格性的证明。严格性由 finite.tex 的证书和 gradient.tex 的解析论证给出，上面已核。

### 读完自己的结论后再读 GPT 内审

- 读 verification/rigidity.md 和 overlap.md 之前，我已独立得出上述结论。两份文件与我的结论一致，没有发现被它们遗漏而我也没发现的问题。

---

## 三、未检查的部分

- 没有重跑 finite.py 1 1500（约 300 秒），沿用 v1 两次审稿的结果和 logs/all.txt。
- 没有读 Suragan 和 DSZ 的正文，只看了 arXiv 摘要；不确认 [Sur §5.2] 的容量约定与本文定义是否逐字一致。
- 没有核对 n=2、3 经典文献是否已刻画等号情形。
- 没有编译 PDF，也没有核对 PDF 与 tex 是否一致。
- v1 部分（local.tex 的逐点不等式、极化、各证书）按约定视为已给定，没有复核。
