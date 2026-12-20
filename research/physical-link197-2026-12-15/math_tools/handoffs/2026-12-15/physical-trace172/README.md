# 第 172 轮　原（29）的守恒余差、格动量与局部热浴

2026-12-17。狄拉克路。接 [第 171 轮](../physical-return171/README.md)。在真号首次改号的同一个时长 \(m_A\)，原色达到固定正失配的充分份数可取 \(n-1\ge C m_A/\beta^{3/2}\)。若另采用同轮指定盒的标架和轨道三次矩联合尾，充分份数可再降到 \(C m_A(1+\log\beta)^2/\beta^2\)。固定两份在 \(m_A\) 的一致正下端仍是缺口。

## 1　同一历史与原色

沿 [原史提取](../../2026-12-12/physical-rg83/INPUT.md)、[普通 S1](../physical-spectra116/RECORDS.md)、[共用定义（29）、（54）–（60）](../physical-stride168/INPUT.md)。正边概率 Haar，各向同性四维基本 \(SU(2)\) Wilson，每个正向面 \(1-\operatorname{Re}P_p\) 一次，实部取半迹。\(V=L^4,\ 8\mid L,\ \beta\to\infty,\ \beta=O(\log L)\)，\(Y=\beta S,\ \rho=e^{-Y}/Z,\ D=\beta^{-1/2}\nabla,\ H_0=D^*_\rho D\)。点规、全部平移、完整 Gauss 热迹、电通量、重数、首根一份及共同四体积减法均沿既定约定。

普通 S1 无界支在 \(u(4,8,32)\) 读 \(X=K_j(1)^2/K_j(2)\to\infty,\ X(K_j(1)K_j(3)/K_j(2)^2-1)=O(1)\)，\(u=2^j u_0\)，工作圆 \(La_{\rm lat}=16u\)。先定有限物理前缀、几何和精度，在同一提取充分晚的参考外盒内取充分细相容格，随后扩外盒，最后增长物理层。任何辅助时间、盒宽与份数的选择都在该格上作。真片硬号 \(h=e_A\)，\(Jh=h(U_1)-h(U_2)\)，\(p_h(m)=\langle h,(1-e^{-mH_0})h\rangle\)，\(m_A\) 是 \(p_h(m)\ge1/4\) 的首个整数。用 [EX96](../physical-press169/TRIPLE.md)、[DK15](../physical-dirac170/SHELL.md) 所余支，\(p_h(1)=O(1/X),\ m_A\gtrsim XL^2\log X\)，并用 [RT83–95](../physical-return171/SMOOTH.md) 的 \(m_A\le e^{C\sqrt\beta L^3}\)。

\(K=Q_0Q_1Q_2Q_3Q_2Q_1Q_0\) 为原角向扫描。\(T=(K\otimes K)P_{\diamond,C}(K\otimes K)\) 取固定整色 \(C\)，给定其余边和每对同名边的六钉内积之和，按真实条件律更新。\(n\) 是预先给定的偶数，\(N=n-1\)。\(T_n\) 在 \(n\) 份独立同参原场上每轮重新均匀完美匹配，所有对均用此 \(T\)，无中途增补。\(T_2=T\)，\(\mathcal D_k(v)=\langle v,(I-T_n^k)v\rangle\)。\(\Gamma_k^{(n)}\) 取头两份的归一化楔积，首末保持次序减去首末换序。实际整数步 \(k\)、单份辅助扩散时长 \(m\) 及物理热长分别记录。

## 2　份数与中心

先独核 [RT113–124](../physical-return171/FORCE.md) 和 [RT138–145](../physical-return171/PHASE.md)。前者在 \(RM\) 一侧用 \((Du)G\)，另一侧才用 \(G^*u=0\)。后者须给 \(D\phi\) 留出两项，非零频差分只作用在近邻，按粗胞的实际偏移分组后才用 Parseval。保留 \(R=(\Delta+\beta^{-1/2})^{-1}\)，扁平连接有零模。再对 \((E-\beta^{-1/2}I)Rf\) 分部，两种次序的矩阵在 [TT11](ROTATE.md) 中相加，另添 \(D\phi\) 和两个局部收缩。逐星保留点规导数，平坦时由色反对称性抵消。用 [TT2](WINDOW.md) 让近对角 Hessian 的平方费用随距离下降，得到 [TT20–21](PHASE.md)
\[
 V^{-1}\|D e^{-tH_0}Y\|^2\le C(t^{-2}+d_*),\qquad
 \mathcal G_0(W_m)+L^2\|a_0\|^2\le C L^2 d_*,\qquad d_*=\beta^{-3/2}.
\]
第一式 \(t\ge1\)，第二式 \(L^2\le m\le e^{C_0\sqrt\beta L^3}\)。用了 [SH34](../physical-shell169/SHELL.md) 的指定面联合尾，并沿 [RT131–137](../physical-return171/LOCAL.md) 作大盒截断。未用 DA1、指定裸点比热、路径紧性或同轮标架。

在 [TT27–36](CENTER.md) 把储备密度参数改成 \(s=Y-F_t\) 的截断，\(F_t=e^{-tH_0}Y\)，原守恒方向仍搬运 \(f^\top W\)。未饱和处散度多出 \((DF_t)^\top W\,\partial_s\phi_s\)，饱和带另付原力。\(t=\sqrt\beta\) 的时间项为 \(m/\beta\)，改取 \(\beta^{3/4}\) 才降至 \(m d_*\)。更直接地取 \(s=0\)，按上式的零频支付整份方向余差，得
\[
 \boxed{\displaystyle 1-\Gamma_{m_A}^{(n)}
          \ge c\,\mathcal D_{m_A}(Jh)
          \ge\frac{c'}{1+m_A d_*/N}.}
\]
这个下端对每个允许的 \(N\) 都成立。足够的奇数 \(N\) 可按 \(C\min(V,m_A d_*)\) 向上取，\(V\) 档来自 [RT36](../physical-return171/TIME.md)。这里增加的是实际原场份数。与 RT114 相比，消去单列 \(L^2\) 门槛，同时改善 \(m_A\) 的系数。

**另用标架。** [TT72–80](FRAME.md) 把同轮 [NV22](../physical-stable172/BOARD.md) 中所需的指定闭盒联合尾精确列作 TT73。用四范作配置截断，最大范计数，有序括号的曲率线性项在格上转移一个差分。上述 \(d_*\) 此时可全部替换为 \(d_{\rm fr}=\beta^{-2}(1+\log\beta)^{80001}\)。这里写明上游固定对数幂，实际取两档较小者。全格四次矩均值本身不足以替代 TT73。

**再用多尺度轨道三次矩。** [TT81–91](ALIGN.md) 另要求同轮 [NV17、20、22](../physical-stable172/BOARD.md) 在给定多级网上的联合尾。末级把两只点规作 Lipschitz 延拓合并，父子之间用相对场的盒均值对齐，相邻点尽可能共用同一只盒，局部均方和最大范分别支付。此时
\[
 \boxed{\displaystyle d_{\rm al}=(1+\log\beta)^2/\beta^2,\qquad
             1-\Gamma_{m_A}^{(n)}\ge c/(1+m_A d_{\rm al}/N).}
\]
这一档还可用 \(F_{\beta/(1+\log\beta)}\) 单独复证充分份数。若只接受 TT73，仍用 TT80；两份联合尾都未采用时保留 TT36。

## 3　固定两份的两种反向比较

1. **局部盒。** [TT37–43](SWEEP.md) 用四色各一单位的部分热流去平滑试量，伴随取反序，方向支撑至多扩大四层。对半径 \(r\le c\sqrt L\) 的盒中任意活动边集 \(D_0\)，外部照原律平均。[TT44–50](CUBE.md) 给真条件期望 \(P_{D_0}\) 的估计
\[
 \|(I-P_{D_0})h\|^2\le C(1-\Gamma_k)+O(1/X)+Ce^{-cL^2},
 \qquad k\ge e^{C\beta r^3}
\]
这里 \(h=e_A\)。面积指数来自给定外场的两份填充交换前缀。若 \(\beta(r+1)^4=O(L^2)\)，末项可删。只比盒内扩散时，[TT63](CLOCK.md) 允许 \(r\lesssim L^{2/3}\)，盒内时间 \(r^2\) 由原核 \(k\ge r^4\) 控制，仍有首步项。没有把该扩散时间代入整盒热浴。另用 DA1 可按 TT64–65 扩展整盒宽度。
2. **整圆。** [TT51–62、69–71](LAYER.md) 对 [BT2](../physical-bath171/PIN.md) 的分层试量单独计算。保留 \(\kappa ff^\top\) 对零频的符号，对远距 Hessian 在低频盒上平均。令 \(\epsilon=e^{-cV/\beta^{25}}\)，则
\[
 \mathcal D_k(Jh)\ge
 \frac{c\mathcal B_t}{1+k^{-1}[t+(L^2/N)(1+t d_*)]}-C\epsilon .
\]
固定两份，\(t=m_A,\ k\ge m_A(1+L^2d_*)\) 时，\(1-\Gamma_k\ge c_R\eta_{m_A,1}(R)-O_R(1/X)-C\epsilon\)。\(\eta\) 是原扩散首末改号且整段总作用偏移不超过 \(R\sqrt V\) 的概率。该式消去了先验的分层空间费用条件，仍缺此带内概率的正下端。[TT66–68](CLOCK.md) 分别给出端点窄而中段宽、另有指定裸点矩条件时的较长时刻。对固定两份的原律，TT70 分母仍需 \(m d_*\)，无法靠加长实际步数单独消去。

## 4　物理三对照与复算边界

沿 [第 170 轮审计](../physical-dirac170/AUDIT.md)、[原磁亲和](../physical-cross118/README.md) 和 [自由模](../physical-noether168/CHECKS.md)。

* 紧致 \(U(1)\) 的一般角纤维为两点，三色轴星和原角向双根不直接适用。\(v_j=\coth(\pi j/32)\) 时磁亲和上端 \(4v_1v_3/(v_1+v_3)^2\) 约 \(0.7594\)，三独立色取三次幂约 \(0.4379\)。Maxwell 横模 \(aE=2\operatorname{arsinh}\sin(\pi/N_x)\)，固定方盒加细给 \(YE\to2\pi\)，固定热长 \(Y\) 后横宽趋于无穷则给零。辅助扩散的双模根 \(8\sin^2(k/2)\) 在 \(k=\pi/2\) 也可达四。
* 两味伴随 Dirac 形式两圈式 \(2-40z\) 在 \(1/20\) 消失。物质或热边界超对称改变作用、漂移及条件律。\(1+3e^{-t/2}\) 有界且严格对数凸也不能确定固定横宽的长轴隙。本路没有判定 Banks–Zaks 对照的相。
* Ising 临界热长 \(Z_c\) 固定时 \(Z_c/u_j\to0\)，固定 \(N_\tau\) 加细时 \(N_\tau a\to0\)。本路取四圆同比增长，未假定跨越热临界的一致混合。

在本目录运行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean
~~~

[check.py](check.py) 核对标签、相对链接、两槽截断、非对易预解式、球联络和局部括号、两次分部、移动密度、四色伴随、秩一项、网格与末级延拓、近端预解式和三对照。[Audit.lean](Audit.lean) 只核有限代数和不等式，直接读已有依赖缓存。解析估计、原律条件化、极限与真号输入均由正文及所引前轮承担。没有新增生产样本或声称物理质量隙。
