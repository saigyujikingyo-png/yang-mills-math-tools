# 第 173 轮　壁内散度坐标与守散度的真曲率校正

2026-12-17，EX 爱因斯坦路 XF1–84。沿 [共同原历史](../physical-stride168/INPUT.md) 和 [第 172 轮 LY1–24](../physical-layer172/README.md)。基本 \(SU(2)\)，四维各向同性 Wilson，单位三球、正边概率 Haar、每张正向面一次、实部为基本半迹。四边均长 \(L,\ 8\mid L,\ V=L^4,\ \beta\to\infty,\ \beta=O(\log L)\)。只比较辅助时钟，无新增生产链。

## 传出量

设 \(B=1+\log\beta\)，常数允许依赖 [NV39](../physical-stable172/FOUR.md) 的原场四次矩、[RT60–67](../physical-return171/SWAP.md) 的真实补偿与分部、[RT83–95](../physical-return171/SMOOTH.md) 的原核壳内平滑。有
\[
 D^\circ=L^3\beta^{-1/2}\exp[C\sqrt{B(1+\log B)}]
                  =L^3\beta^{-1/2+o(1)} .
\]
对原 (29) 指定中央色、每对同名边逐对保和的 \(T_2\)，以及 [RT1](../physical-return171/MATCH.md) 的偶数份均匀配对 \(T_n\)（固定同色或每对独立抽色），任意逐场有界、交换头两份为负的有限列 \(v\)，有
\[
 \boxed{\quad
 \langle v,T_n^m v\rangle\le
 C\big(e^{-c V/\beta^4}+m^{-\zeta}\big)\|v\|_\infty^2,\qquad
        m\ge e^{D^\circ},\quad \zeta>0 .\quad}
\]
同式适用于两份原辅助扩散 \(e^{-m\mathcal H}\)。常数不随份数或列数增大。若只接 [ES75](../physical-spin172/TAIL.md) 的单盒输入，第一项换成每个固定 \(N\) 的 \(O_N(\beta^{-N})\)。这是条件于所列上游的原场纸面推导。Lean 只核有限代数。

在 [普通 S1](../physical-spectra116/RECORDS.md) 无界支，空间 \(u(4,8,32)\) 上读取 \(X=K_j(1)^2/K_j(2)\to\infty\) 与 \(X(K_j(1)K_j(3)/K_j(2)^2-1)=O(1)\)，\(L a_{\rm lat}=16u,\ u=2^j u_0\)。先固定物理前缀与精度，在充分晚参考外盒中取充分细的相容格，随后扩原外盒、增加物理层。指定相、Gauss 真热迹、标记和整数时间均不变。由 [CF1](../physical-clock160/README.md) 的同史真号 \(h=e_A\)、\(Jh=h(U_1)-h(U_2)\)，
\[
 \log m_A\le D^\circ,\qquad
 \sup_{n\ {\rm 偶}}\big(\Gamma_m^{(n)}+\langle Jh,T_n^m Jh\rangle\big)
     \le C(e^{-cV/\beta^4}+m^{-\zeta})\quad(m\ge e^{D^\circ}) .
\]
\(\Gamma\) 保留原顺序减换序。\(m_A\) 是扩散首次四分之一失配时刻。结论没有在该首次时刻给出固定两份真核的失配下端，未排除极慢支、未给逐壳谱隙或物理质量隙。

另按主控的 [参照点递推](../physical-orbit173/ANCHOR.md) 和诺特的带权散度坐标，独立复核并改用相邻比 \(B\) 的联合选网。若有 OR2 的原场四次矩预算 \(M V\) 且 \(\eta=o(1)\)，可在该路用 \(C M^{3/4}B^{61}L^3/\sqrt\beta\) 作时间对数上端，见 [参照点独核](ANCHOR-AUDIT.md)。上文 XF 的三维壁规与真曲率校正独立成立。

## 独立使用规壁部分

把统一切宽取为 \(1\le d\le\lceil\sqrt\beta\rceil\)。只计需要单点上端的 Gibbs 规、网格记录、壁边 Haar 和三维盒行列式，费用对数至多
\(K^\circ L^3 d/\beta\)，其中 \(K^\circ=\exp[C\sqrt{B(1+\log B)}]\)。连同三维散度星的真实变角费用，另加
\(K^\circ L^3/(d\sqrt\beta)\)，在 \(d\ge\beta^{1/4}\) 与前式同阶或更小。证明见 [XF75–84](COST.md)。保留下来的单点费用只读二维交界和稀少的失败补充点。

| 可独立核查的步骤 | 实际改变 |
|---|---|
| [XF1–14](CHART.md) | 欧氏延拓再从小球内随机点投回 \(S^3\)，任意旧壁损 \(s\) 及对数。三维散度只读切向六边，四维盒用 \(s/(1+t)\) 权。 |
| [XF15–28](GRID.md) | 二维交界先定，面内递归，再填四维。给旧壁后用真正归一化的临时规选平移。拒绝分支只乘剩余质量。 |
| [XF29–48](HODGE.md) | \(\mathcal F=\sqrt{2/(1+\Re P)}\Im P\) 精确平方。隐式校正作用在非壁边，\(\delta K=0\)，不动旧壁。将传遍盒的非线性项转成只在实际活动面上计价的起点权。 |
| [XF49–60](BAND.md) | 切带随当前长边 \(R\) 取 \(h_R\asymp\max(1,\sqrt\beta R/L)\)，用递归的左右权相接。真面和成功星分别做全局符号抵消，整盒雅可比按更宽的带求和。 |
| [XF61–74](RETURN.md) | 固定未补能输出，再分离反向时间上确界。三角逆映射使整棵未触及子树仍归一。补能只沿真实总作用，撤规到严格交换，再用原保和亏投影。 |
| [XF75–84](COST.md) | 用三维总层数的精确几何和优化 \(J\)，分拆固定宽的壁费。 |
| [反测与物理限序](AUDIT.md) | 四块实际校正后的壁项 \(-17/32\)、变动 Gibbs 质量、真实总作用与读数边界。 |

## 离线复算

在项目根运行

~~~sh
python3 -IB math_tools/handoffs/2026-12-15/physical-fold173/check.py --lean
~~~

[脚本](check.py) 使用 Python 3、NumPy，固定种子 173 和 173131。省略末参数只运行有限检查。加参数时按 VerifiedCore 的工具链版本读取本地 Mathlib 缓存，在本目录 [Audit.lean](Audit.lean) 上以警告为错误检查 69 个有限引理及公理依赖，其中 62 个对应 XF，7 个对应参照点核查。无网络、无输出文件，不写冻结工程。未用数值通过代替原场尾、离散核、概率树、总能换元或物理历史的解析证明。
