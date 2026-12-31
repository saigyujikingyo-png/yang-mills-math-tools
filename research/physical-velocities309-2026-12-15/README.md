# 第 309 轮　长轴整数的速度门槛、条件局部极限与可读模数

2026-12-30，主控与两份独立核查合订。承接 [#307](math_tools/handoffs/2026-12-15/physical-axialband307/README.md) 与 [#308](math_tools/handoffs/2026-12-15/physical-rootmarks308/README.md)。重点是一个可以排除的条件分支。临界偏置若达到最小常数，则即使先看到**完整横整数及一道带噪的能量**，纵向整数的分布仍被逐格决定。偏置若仅有常数上端，按报告选择模数的可用范围也已超出原有理缝的最大分母。

## 输入与次序

四维各向同性纯基本表示 \(SU(2)\) Wilson，正边概率 Haar，反边取逆，每个正向面一次 \(\exp[-\beta_{\rm W}(1-\operatorname{ReTr}U_p/2)]\)。保留真实时间键、平移、通量、全 Gauss 迹、实际四体积共同减法、正整数重数和指定支撑相。沿 [A277.1–9](math_tools/handoffs/2026-12-15/physical-peakrelay277/README.md) 假设普通全尾 S1、固定正紧盒上端和标记上升，反设固定正紧盒的三维真零动量归首近零计重无界。固定充分大的 \(m\)，取任意晚的 [#302 下穿峰](math_tools/handoffs/2026-12-15/physical-peakturn302/Heat.md)，\(L=\log X,\ T\sim mL\)。用正整数时步、对角切口、辅助空间与实际分母的既有输入。每层先列有限形状、格步、分母、精度及端点余量，在同一原历史的充分晚外盒取相容充分细格，所得实表中才令物理层增长，最后可沿子列增大 \(m\)。窗口与测试可依赖物理层，不能依赖随后的原格细化。

换轴后时间 \(x\)，空间 \((T,1,1)\)，热概率 \(p_x(i)=e^{x\mu_i}/Z(T,x)\)，纵向整数 \(k\)，横整数 \(\ell\in\mathbb Z^2\)，\(P=2\pi k/T\)。负带即 \(\mu<0\)，这些根通常在归首高能区。\(A>1\) 是 [S8](math_tools/handoffs/2026-12-15/physical-axialband307/Seams.md) 已付的分母系数，\(d=1/A\)。速度指 \(|k|/T^2\) 的比值，不是物理传播速度。

## 三个可直接检查的结论

1. [V1–36](math_tools/handoffs/2026-12-15/physical-velocities309/Velocity.md) 与 [独立审计](math_tools/handoffs/2026-12-15/physical-velocities309/Audit.md) 给短硬窗、实角延伸、锐偏置常数及匹配例。令 \(\gamma=\pi d/(2\log T),\,D=(2\gamma/\pi)\log(1/\gamma),\,h=2\pi D/T,\ M=E_\nu\cosh(\gamma\min(|P|,T))\)。按 [SA13–14](math_tools/handoffs/2026-12-15/physical-velocities309/Signal.md)，原峰 \(x=1\) 的 \(\nu\) 要在固定负带作非负筛选并取双横零。固定小左倾 \(x=1-\delta\) 可直接在完整 \(p_x\) 上取双横零。
2. [SA1–5](math_tools/handoffs/2026-12-15/physical-velocities309/Density.md) 与 [SA15–18](math_tools/handoffs/2026-12-15/physical-velocities309/Signal.md) 用实节点密度和同一截断多项式。若 \(\nu(|k|\ge vT^2)\le e^{-\lambda T}\) 对某固定 \(\lambda>0\)，在原峰 \(v<A^2/2\) 或固定左倾 \(v<A^2\) 时，已有某个 \(a_0<\pi d/2\) 的缩小偏置使对数至少 \(T^\eta\)，\(\eta>0\)。若不付此尾，还可在高速度上单加任意小固定斜率的线性费用，保留一个确切纵整数和一只宽 \(e^{-T^\eta}\) 的能窗。左倾版本的倍增用整条未筛实角非负，不能直接传给原峰切下的负带。单独的 [SA20](math_tools/handoffs/2026-12-15/physical-velocities309/Modes.md) 说明锐常数、真实非负角型和多项式带宽可以共存，未实现全部实表。
3. [F1–14](math_tools/handoffs/2026-12-15/physical-velocities309/Fiber.md) 令 \(W\) 为横整数及加独立固定带限噪声的能量。若 \(M=O(1)\)，则任意预定 \(c<1\) 下
\[
 E\sup_{Q\le c T/D}\max_{r\bmod Q}
       |Q\nu(k=r\bmod Q\mid W)-1|\longrightarrow0 .
\]
若 \((D/\gamma)^2\log M\to\pi^2/2\)，则上端可改成 \((1+o(1))T/D\)，任何固定比例的增加都失败。更有
\[
 E\sup_j\left|\nu(k=j\mid W)/h-
       4\pi\cos^2(hj/2)/(\pi^2-(hj)^2)^2\right|\to0,\qquad
                         I(k;W)\to0 .
\]
用连续值补去奇点。互信息另用 CH1 尾。若缩放弱极限有正方差的独立高斯分量，F8 迫使临界代价严格更大。F14 的上确界没有给条件化到每个罕见报告后的逐点一致性。[SA6–12、19](math_tools/handoffs/2026-12-15/physical-velocities309/Tails.md) 给横整数高斯尾加任意固定逆幂余项和端点信息界。

## 限制与反查

* 这排除三种同时性。一是偏置有界又在上述模数出现持续的报告后偏差。二是临界代价饱和又保留可读的纵向信息。三是临界饱和又有非平凡独立高斯分量。尚未证明原 Wilson 必须使其中某种发生，亦未得到共同正隙、S1 或有限纵长 32 的输入。
* 紧致 \(U(1)\) 的平坦角与通量不能删。三色 Maxwell 的自由纵模 \(E=2\pi/x_{\rm long}\) 在方盒 \(x_{\rm long}=Y\) 给 \(YE=2\pi\)，固定 \(Y\) 伸长才趋零。独立高斯分解假设指 F8 的缩放极限，不能仅凭模型有高斯场而套用。Banks–Zaks 或热边界 \(\mathcal N=4\) 若同比热迹有界，缺少下穿所需的平台发散，物质场正性另需检查。固定 \(Z_c=1/T_c\) 的三维 Ising 临界路径缺少四轴同比前件。本稿没有分离这些模型的动力学。
* 复算用 `OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean`。四入口 [velocity.py](math_tools/handoffs/2026-12-15/physical-velocities309/velocity.py)、[signal.py](math_tools/handoffs/2026-12-15/physical-velocities309/signal.py)、[fiber.py](math_tools/handoffs/2026-12-15/physical-velocities309/fiber.py)、[slant.py](math_tools/handoffs/2026-12-15/physical-velocities309/slant.py) 分别核 51,810、54,611、91,684、22,847 项，含有理数和浮点对照。[Audit.lean](math_tools/handoffs/2026-12-15/physical-velocities309/Audit.lean) 只核 26 条代数及标量式。整数网、频率积分、条件极限和上游物理前提仍是纸面证明。未开新生产链。OpenAI 数学仓库本轮核到 [0364b3e0](https://github.com/openai/math/commit/0364b3e06d1c3b91010358658966a9ae79491f15)，沿用前轮公开版本，无新输入。
