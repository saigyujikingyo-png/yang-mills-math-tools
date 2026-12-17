# 第 184 轮　一张近片报告能否区分两种远号

2026-12-17。主控、诺特、EX、狄拉克。沿 [式 (29)、(54)–(60) 的输入](math_tools/handoffs/2026-12-15/physical-stride168/INPUT.md)、[SP1–10](math_tools/handoffs/2026-12-15/physical-split182/AVOID.md)、[第 183 轮的两类交换](math_tools/handoffs/2026-12-15/physical-braid183/README.md)。普通 S1 无界支，四维基本表示 \(SU(2)\) 原 Wilson 单面权，同一历史与原尾、指定相与完整 Gauss 迹、真空首根、通量和整重数、共同四体积减法保持。取空间 \(u_n(4,8,32)\) 的原热表 \(K\)，工作方盒四周长 \(La_{\rm lat}=16u_n\)，\(8\mid L\)，其中 \(u_n=2^nu_0\)。要求
\[
  X=K(1)^2/K(2)\to\infty,\qquad
  X[K(1)K(3)/K(2)^2-1]=O(1),\quad M=X+O(1),\quad\ell=\log M .
\]
保留 [B1–3、B11–12、B18](math_tools/handoffs/2026-12-15/physical-bands140/README.md)、[XD6–7](math_tools/handoffs/2026-12-15/physical-diagonal176/CUTS.md) 及 [XL1–4](math_tools/handoffs/2026-12-15/physical-slab180/README.md) 的同史输入，包括有界的调平常数和工作盒的短时热尾。固定物理前缀、几何与精度，沿参考外盒、相容细化、扩外盒、最后增加物理层的顺序，可取 \(L\ge X^4\) 及固定分母。正性用真短时整步，不用任意实谱幂的逐点正性。

## 检验和结论

远号 \(Y\) 在方盒 \(t=\pm3/8\) 的两片读取。\(H_1\) 是 \(t=\pm1/8\) 两片沿 \(x\) 的同一半。两只壳的中心、半径和接触边按 [CR1–7](math_tools/handoffs/2026-12-15/physical-cross181/ROOT.md)。第一只给空资料，第二只给 \(H_1\) 穿过其环区的原边 \(m\)。内侧叫行，外侧叫列。\(D\) 是正配对对换后配对的密度比，\(\Theta(k)=E(1-k/D)_+\)。换两行时用两独立根，若给 \(m\)，须标明是同 \(m\) 下独立抽还是各用自己的 \(m\) 解释外来行。单列只给一根和一个从本根行边缘另抽的行。

**新的端点**。若第一只原壳有某个 \(1\le k=o(X^2)\) 使 \(\Theta_1(k)\to0\)，整份 \(H_1\) 和 \(Y\) 的联合律到边缘积的 TV 趋零。于是原来给共同 \(m\) 的第二只壳对任意 \(k'=o(X^4)\) 必有 \(\Theta_2^=(k')\to1\)。单列第一只壳在 \(o(X)\) 处的相同前件也足够。第一只改成每壳一张长度至多十二的中性短圈表再给一个绕方框的符号，独立结论适用于横向两中心同时取商后的半片，第二只原壳仍承担四次幂。没有给出这些前件在原 Wilson 提取上成立的证明。

* [CL1–10](math_tools/handoffs/2026-12-15/physical-column184/CENSUS.md) 在一个固定正宽内放 \(O_\delta(\log X)\) 次同步读数，按给号的两片条件律做逐对检验。只要两行 TV 距离超过固定 \(\delta\)，不可能同被一份记录接受。保留号的拒绝错误按整个原律计 \(O_\delta(1/X)\)，预定移出的 \(o(1)\) 质量一律放行。逐对投票在给号的参考桥上完成，整张拒绝表只换一次律。
* [CL11–22](math_tools/handoffs/2026-12-15/physical-column184/ROWS.md) 给两种交换和单列实验的完整端点。给两份独立原场、第二项按 [BR3–5](math_tools/handoffs/2026-12-15/physical-braid183/BRAID.md) 送行时，只需 \(k_1=o(X^3),\ k_2=o(X^4),\ k_1 k_2=o(X^6)\)，同根的 \(E\min(1,k_1/D_1,k_2/D_2^\times)\to0\)。单列是两项均 \(o(X^2)\)，乘积 \(o(X^3)\)。同 \(m\) 的旧版保持 CL21 末行和 CL22 的不同常数。
* [CL23–28](math_tools/handoffs/2026-12-15/physical-column184/SAME.md) 证明同根结论还能在两套真实整数计数表上联合用。各自的比较律保留原计数和同侧辅助读数，不对另一种几何另加条件。这一步也补足 BR18 未给的同根保证。位数及真行边缘的计算量仍随裸格增长。
* [CL29–35](math_tools/handoffs/2026-12-15/physical-column184/CENTRE.md) 用同一行检验四份翻转号。各侧的商记录只在给本侧商壳后补出。两壳的未报位没有按独立或均匀重抽。

## 三路独立输入

1. [诺特 WY](math_tools/handoffs/2026-12-15/physical-weave184/README.md)。单只壳的完整中性读数弱时，给核心后的横纵交割网有任意固定阶的缺口检验。WY49a–g 把两普通两斜向的交点收到同一核心。给四元中性号在实际号上的先验质量 \(p_F\)，两组外臂的条件近一奇异数至少有 \(1/(\sqrt k\,p_F)\) 阶，按真根高概率下端计。只负担 \(X/\sqrt k\) 阶时四号须有紧的互报名单。没有把它当成四套物理根。
2. [EX FI](math_tools/handoffs/2026-12-15/physical-film184/README.md)。对任意两套分开固定物理距离的原读数，真交比有 \(E\log^+D\le C L^3\log^C(2+\beta)/\sqrt\beta\)。适用于两条折面。网格孔距 \(d\)、桥宽 \(b\) 的附加项及条件口径见 FI3–5，有限间隔与重接另计。仍远大于判别所需的 \(\log X\)。
3. [狄拉克 DAC](math_tools/handoffs/2026-12-15/physical-action184/README.md)。总作用的正质量区间数、宽度、密度下界误差及两半作用差落在同一宽度内的概率，给出总作用无法准确读号的检验。DAC73–82 不要求密度上端，DAC94–99 用同一组三数同时查不同交换。实际作用的均匀条件和首达均未证明。

## 审计边界

CL 的抽象比较不区分群。\(U(1)\) 和三色 Maxwell 的纵模 \(E=2\pi/x\) 在方盒 \(x=Y_{\rm box}\) 给 \(Y_{\rm box}E=2\pi\)，固定 \(Y_{\rm box}\) 后送 \(x\to\infty\) 给零。连续中心不能用 CL34 的四个号收费。自由高斯两模和裸格 \(1/\beta\) 均未作为物理低能下端。固定形状的非平凡共形双根有三迹行列式正贡献，不满足此退化热表的推导前提。未由形式两圈零点排除两味伴随 Banks–Zaks 窗口，热边界物质和超迹都要另核。固定物理 \(Z_c=1/T_c\) 的三维 Ising 解禁闭窗口有 \(Z_c/u_n\to0\)，与这里同比增大的四周不同。

未得到足以排普通 S1、排全零标记堆积或极慢支的反向量，未得到单尺度 32 的真动力学下端。没有从辅助慢谱或一个弱壳前件推出物理质量隙。三座冻结库只读。

~~~sh
for t in column weave film action
do
  OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-${t}184/check.py --lean
done
~~~

[主稿程序](math_tools/handoffs/2026-12-15/physical-column184/check.py) 复算 972 份有限正热核检验、48,612,312 条有权路径、175,616 个三带投票、240 张正表、473,674 个移窗门槛、130,380 个整数格解码和 96 个四翻转表。[主稿 Lean](math_tools/handoffs/2026-12-15/physical-column184/Audit.lean) 只核对标量代数，四稿合计核查 295 条声明。未形式化短时核估计、条件测度、几何拼接、限序或原四维定理。没有新增生产链。
