# 第 171 轮　真盒对数收益到 \(\beta^{1/3}\)，物理宽度的稀疏壁检验

2026-12-17，爱因斯坦路 EF1–69。对 [XC1–17](../physical-exchange170/SHELL.md) 的[独立核查](AUDIT.md)未发现推翻其同壳计数的缺口。

**已证的加强。** [EZ50–57](../physical-einstein170/GROW.md) 中的 \(q\) 可由 \(c\beta^{1/4}\) 增大到 \(c\beta^{1/3}\)。原四维单面 Wilson、同一批原号、同一张表，逐号同时在所有 \(1\le R\le q\) 多除一份 \(\log X\)，其它宽度及 Fisher 也保留原上端。无需十五带中档稀少。\(q a_{\rm lat}\to0\)，因此这项提高尚未覆盖固定物理半径。

**物理宽度。** 在同一张表上，[EF49–59](CONE.md) 把所缺的原盒条件 KL 等价地交给稀疏分隔壁的读数。在先加细的固定物理宽度，全部内边都可经过真条件更新，末壁只留 \(O(R^{7/2})\) 根，局部依赖范围扩宽 \(O(R^{3/4})\) 格，分隔壁与原盒的条件 KL 差为 \(o(e_j(R/L)^6/\log X)\)。[EF62–69](REVERSE.md) 给出逆向的时间和维数。若 \(n\) 个原号在一只物理盒的费用仍保留固定比例，扣掉全部整盒外部信息后，至少 \(n/3\) 维同批原坐标的相关须在局部扩散 \(cR^2\log X\) 及真壁回路 \(c(R/q)^2\log X\) 次中仍可见。这些是对原律的条件推论。没有证明剩余壁上的上端或排除这种慢相关。

## 1　同一原履历与归一

按 [原提取及裸耦合](../../2026-12-12/physical-rg83/INPUT.md)、[共同约定](../physical-stride168/INPUT.md)、[普通 S1](../physical-spectra116/RECORDS.md) 无界支。在空间 \(u_n(4,8,32)\) 读
\[
 X=K_n(1)^2/K_n(2)\to\infty,\qquad
 X\big(K_n(1)K_n(3)/K_n(2)^2-1\big)=O(1).
\]
工作圆 \(L a_{\rm lat}=16u_n,\ 8\mid L,\ u_n=2^nu_0\)。先定有限物理前缀、布局及精度，沿同一历史在充分晚的原外盒取充分细的相容原格，再增长物理层。保留共同四体积减法、指定相、完整 Gauss 迹、真整数时步、电通量和平移标记、首根一份及全部重数。用 \(\log L\asymp\beta\)，可令 \(\ell=\log X\le\beta^{1/4}\)。每条正边一份概率 Haar，\(\Re P_p\) 是基本 \(SU(2)\) 半迹，
\(\rho=Z^{-1}\exp[-\beta\sum_p(1-\Re P_p)]\)，\({\cal D}=\beta^{-1/2}d\)。\(\ell\) 在每次加细前已定。

任意预定 \(0<\omega<1\)，至少 \((1-\omega)M\) 个原片硬号，\(M=X+O(1)\)，有一张光滑、点规与全平移不变的概率表 \(w_j\)，含补号，正号闭支撑 \(S_j\) 互斥。置
\[
 \alpha_j=E_\rho w_j,\quad f_j=w_j/\alpha_j,\quad \xi_j=f_j\rho,\qquad
 G_j=\{A_{\rm hard}=I=j,\ w_j=1\}.
\]
\(I\) 为原平移多数。EF48 保留 [EZ17](../physical-einstein170/TABLE.md) 的所有好列，\(\sum e_j\le C/X\)。再只删 \(e_j>C_\omega X^{-2}\) 的列，便得上述数目，且
\[
 \rho(S_j\setminus G_j)+\rho(\{A_{\rm hard}=j\}\setminus G_j)\le C_\omega/X^2,
 \quad \rho(G_j)\asymp\alpha_j\asymp\rho(S_j)\asymp X^{-1},
\]
\[
 \xi_j(G_j)\ge 1-C_\omega/X,\quad f_j\le C X,\quad
                        D(\xi_j\Vert\rho)=\log X+O(1).
\]
熵下端按支撑，熵上端按密度。对 \(D\subseteq D_R(x)\)，\(1\le R\le L/16\)，给 \(D^c\) 的真条件期望为 \(P_D,\ Q_D=1-P_D,\ d_D(f)=E_\rho f\log(f/P_D f)\)。由 [EF48](BOX.md)，令 \(q=\lfloor c_*\beta^{1/3}\rfloor,\ c_R=\ell^{-1}\) 在 \(R\le q\)，其余为一，
\[
 \boxed{\begin{aligned}
  \|{\cal D}\sqrt{f_j}\|^2+\sum_{e'}d_{\{e'\}}(f_j)
       &\le C_\omega/(XL^2\ell),\\
  d_D(f_j)+\|Q_D\sqrt{f_j}\|^2
       &\le (C_\omega/X)(R/L)^6 c_R,\qquad
  \operatorname{osc}_{D} w_j^p\le C_p(R+q)/L\quad(p>0).
 \end{aligned}}
\]
单边取 \(R=1\) 对 \(4L^4\) 根求和即可。振幅取整条纤维上的极差。补号不作同样的归一承诺。若有额外的原片 [EZ64–73](../physical-einstein170/VOTE.md) 率，可在那张多带表上也将 \(q\) 增大到同阶，费用按其 \(b_X\) 再乘。确实 EZ70 直接给扩大到 \(L/16+Cq\) 的八次振幅，所需固定间距仍有余量。EF39–47 中 \(e\) 改为 \(\Delta_j\ge X^{-2-\sigma}\) 即可，例外指数的支付不变。两张表各自同时覆盖全部宽度，不能把不同构造的最低费用逐宽度拼在一起。

按 [FO22–24](../physical-fisher159/README.md) 的保支撑试验，先定真条件盒序列与辅助扩散时长 \(s\)。从 \(U\) 出发，全程留在同一 \(S_j\) 的概率为 \(p_j(U)\)。由上式同 [EZ57](../physical-einstein170/GROW.md) 得
\[
 E_{\xi_j}[-\log p_j(U)]\le
 \frac{C_\omega}X\left[\frac{s/L^2}{\ell}
                    +\sum_k (R_k/L)^6 c_{R_k}\right].
\]
若在 \(G_j\) 的正比例起点上，真实末端回到 \(S_j\) 的概率至多 \(C/X\)，则方括号至少 \(c_\omega X\log X\)。只用 \(R_k\le q\) 时，未除 \(\ell\) 的总量至少 \(c_\omega X(\log X)^2\)。

## 2　证明入口与可否证点

1. [EF1–13](CHART.md) 用相对 Coulomb 切片和四维四范数。保留选规行列式。对作用量 Hessian 的有序括号按面分部，消去直接估 \(DZ\) 时多出的整盒作用量。真条件双根只需同壁小规。
2. [EF14–26](PARTITION.md) 对任意壁比较真配分函数与相对高斯分母，误差 \(C r^3(1+\log(\beta/r^3))(1+\tau_B)\)。分隔壁上保留两族切向面逐串积分，并在反向扣回森林规自由度，从而不会多付 \(r^3\log\beta\)。小图中的均值须沿强凸插值延续。各分盒层传递同一高距离代价。
3. [EF27–36](SENSORS.md) 以 \(m_B+b_B\) 的高值控制外壁，按原正转移反射且允许末段未铺。给一只母盒能以同一费用控制少数任意细的子壁。大壁跨缝用整只小盒的位置**最小**权和高价个数。由 [EF37–48](BOX.md) 五轮传递及全平移平均，得同表。若 \(r/\beta^{1/3}\to\infty\)，[EF60–61](CONE.md) 在真 Wilson 律上给 \(\tau_B\ge c r^3/\beta\) 除去 \(e^{-c r^3}\)，故固定小壁阈值到此失效。
4. [EF49–59](CONE.md) 设 \(J=P_t\cdots P_1\) 为网格真条件投影积，\(\pi=Jw_j,\ M_D=P_Dw_j\)。在 \(\sum_\nu (s_\nu/R)^2 c_{s_\nu}\le C/\ell\) 的任一预定序列中，
\[
 0\le d_D(w_j)-[E_\rho(P_t w_j)\log(\pi/M_D)]_+
                           \le C e_j(R/L)^6/\ell .
\]
每步可用不同网。末端逆读与整盒重抽的命中率之比需要实测。只知给定始末处的整体差率很小还不足以省略对数。若在所有较大宽度均能给出右侧同阶的正交叉对数上端，就得到该表全宽度的对数收益。该条件也必要。
5. [EF62–69](REVERSE.md) 只测一只盒的局部回路，可核对同批号失效的数目。大额门槛 \(\delta e_j(R/L)^6\) 对应 \(\theta=\delta/[1+\log(1+(R/L)^2/\delta)]\)。前述局部时间须再乘 \(\theta\)。对 \(\delta=1/\ell\) 不能漏掉 \(1+\log(1+(R/L)^2\ell)\)。在固定比例以上的物理宽度，可用最大允许盒的单项回读。若要一直下探到 \(R\asymp q\)，须维持尺度一致性。

## 3　物理反查

按 [EX 检验](../physical-press169/TEST.md)、[EZ 限序](../physical-einstein170/LIMITS.md)、[OD 限序](../physical-order166/README.md)。

* 紧 \(U(1)\) 若每盒先加细，\(\beta=B_0\log(1/a_{\rm lat}), B_0>8\)，平坦角可令 \(X\) 发散，磁模却使 \(K(2)/\sqrt{K(1)K(3)}\) 的上极限小于一。三份同样。固定耦合三色自由 Maxwell 保留整数通量，热边 \(\varrho x\)，固定 \(Z,\ x=Y\to\infty\) 时 \(X\asymp x^3\)，通量的三迹比为极限 \(64/27\)。先固定 \(Y,Z\) 再令 \(x\to\infty\) 时热迹极限有限，首纵模的 \(Y E_\gamma=2\pi Y/x\to0\)，前一种顺序给 \(2\pi\)。四边同比得另列。未对交换群使用 EF9 中的非阿贝尔括号。
* 若固定形状上的归零热表有限且同时有真空和正能根，严格 Cauchy 给三迹比 \(>1\)，\(X\) 有界。这是含物质共形模型的条件对照。未从此推断 Banks–Zaks 红外相。费米热边和物质行列式会影响轴交换或改变原纯规权，热 \(\mathcal N=4\) 同样。
* 三维 Ising 型解禁闭临界若固定 \(Z_c=1/T_c\)，则 \(Z_c/u_n\to0\)。不能把[固定厚度](../physical-cross118/README.md)的常数当作对四边同比一致。
* 自由高斯双模 \(F(t)=\sum_i a_i e^{-2\lambda_i t}\) 给 \(\partial_t[-(\log F)'/2]=-2\operatorname{Var}_{a,t}(\lambda)\)。正权异根时严格负，单个短时率无法替换混合谱。最低格符号 \(4\sin^2(\pi/L)\ll\beta^{-1}\)，若直接加 \(1/\beta\) 会压过它，转物理平方量再乘 \(a_{\rm lat}^{-2}\)。EF12 的 \(\beta\) 恰好与 \(|{\cal D}|^2\) 的归一相消。EF39、42 需要 \(q^2\ell/\beta=o(1)\)，未宣称额外省掉裸 \(\beta\)。
* 工作圆上按轴复制 EF28 仅用原真转移正性，没有推出异轴同号或十五带中档稀少。未删[共同输入 (58)](../physical-stride168/INPUT.md) 的 \(d\chi\) 和括号。局部条件扩散与真热浴回路不提供物理传递谱的正隙。未证普通 S1，也未排除其无界支。

## 4　离线复算

从项目根运行

    OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-fibre171/check.py --lean

[check.py](check.py) 用 Python 3、NumPy 和固定种子，不读外网、不写结果文件。省略最后参数可只作有限检查。加入该参数后读本地 VerifiedCore 的工具链版本和 Mathlib 缓存，以警告为错误检查 [Audit.lean](Audit.lean) 的 28 个标量引理和所依公理。有限检查含四种相对 Hodge 盒、选规雅可比、87 张非交换面、145 组分隔壁计数、有余段反射、跨缝、64 状态真条件更新的 100 种读数和去外场回路。它们核算代数、几何和有限例，未抽取 Wilson 系综，亦未将本轮分析定理整体形式化。
