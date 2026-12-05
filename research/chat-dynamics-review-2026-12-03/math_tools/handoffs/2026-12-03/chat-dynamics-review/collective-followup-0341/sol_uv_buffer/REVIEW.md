# 同源缓冲与真实读边域的有限表示尾

## 冷审与双环补充

DYN-01 的有限空间普通 Wilson 真空一步界、固定物理能带投影和实际 Gram 条件下的表估计成立。固定中央片独立单现边以外的全部边，条件 Wilson 权逐边分解。每个基本表示条件均值的算子范数至多 \(s=\sqrt{1-3/(6\beta+4)}\)。中央环迹的方差经 \(4B_C^2=1+\chi_1(U_C)\) 趋于 \(1/4\)。中心化条件投影压缩保持系数 \(s^k\)。下一时间层属于外域，普通真空 Markov 识别给 \(\|P b_C\|\le s^k\)，再由 \(H=-a^{-1}\log P\) 得 \(\|1_{[0,\Lambda]}(H)b_C\|\le e^{a\Lambda}s^k\)。细化结论明用 \(\beta(a)=O(\log(1/a))\)、\(k\gtrsim a^{-1}\)。经典周长上界针对 Wilson 环期望，这里的物理转移重叠和 Gram 需要自己的估计。[Simon–Yaffe 原文](https://doi.org/10.1016/0370-2693(82)90815-2)

DYN-03 的双区间方差常数 \(2^{-17}(1+r)^{-2}\)、中心化和投影因子都通过。常数在每根基本线性空间中的平方投影为 \(u(r)^2/E_r x^2\)，由独立条件律乘积，中心化保持相对界。每项以同一组边各一次时，得到 \(\|P\Pi_{\rm trunk}\|\le [1-2^{-17}/(1+6\beta)^2]^{k/2}\)，覆盖病态 Gram 与任意行数。不同干线且 Gram 很差的混合表需要另控干线间夹角。同边即使只在两个因子各出现一次，基本表示张量积也可含平凡分量。

**双环乘积的补充。** 固定基元 \(b_\alpha=Q_\alpha-EQ_\alpha,\ Q_\alpha=\prod_{i=1}^{j_\alpha}B_{C_{\alpha i}}\)。同一基元的环互不共边，\(j_\alpha\le j_0\)，每环有至少 \(k_0\) 条独立边。释放任一环的独立边恰只进入一个因子，给 \(\|P b_\alpha\|\le s^{k_0}\)。展开 \(4^{-j_\alpha}\prod_i(1+\chi_1(U_{C_{\alpha i}}))\)。每个非空项释放其中一个伴随环的边，其余伴随迹绝对值至多 \(3\)，故
\[
 |E Q_\alpha^2-4^{-j_\alpha}|\le 4^{-j_\alpha}(4^{j_\alpha}-1)t^{k_0},\qquad t=6\beta/(6\beta+4).
\]
在两个基元的无向**边并集**对称差里选 \(k_{\rm d}\) 条独立边，整对的每条释放边仅出现一次，给 \(|\langle b_\alpha,b_\gamma\rangle|\le s^{k_{\rm d}}+s^{2k_0}\)。若表有 \(d\) 列，其实际 Gram 下端可取
\[
 g_*=4^{-j_0}-t^{k_0}-s^{2k_0}-(d-1)(s^{k_{\rm d}}+s^{2k_0}).
\]
当 \(g_*>0\)，对列算子按 Gram 方根白化，得到 \(\|P\Pi_{\rm raw}\|\le\sqrt{d/g_*}\,s^{k_0}\)。\(d\) 多项式、\(j_0\) 固定、\(k_0,k_{\rm d}\gtrsim a^{-1}\) 时，固定低能带仍超多项式衰失。若同源目标满足 \(N=e^{-\delta H}N_-\)、\(\delta\ge a\) 且 \(N_-^*N_-\preceq L_0D\)，甚至直接得到 \(N^*\Pi_{\rm raw}N\preceq L_0\|P\Pi_{\rm raw}\|^2D\)，不需选择能带。

odd-physical 每个布局的 A 环在不同 \(y\) 平面，B 环在不同 \(x\) 平面。四个主词是单双环基元的线性组合。固定布局的同向不同基元至少有一整环位于未配对平面。异向的横边方向不同，横宽给对称差下端。若沿细化保持平面分开、非零物理横宽且无绕回退化，则原四词单布局线性表也满足这一补充。若拼入许多不同布局的平移，要按实际无向边并集去重并重新核对最小对称差。此处没有涵盖固定微观对照列与任意混合字典。[原词定义](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ee65e86232d8e5a03a5726591d99e18437626d87/research/odd-physical-2026-12-04/math_tools/handoffs/2026-12-04/odd-physical/DESIGN.md)

### 两种热圆分母

- **odd-physical，ee65e862。** 偶母 \(e=(b_0+b_{-1})/2\)，奇子是同母平移差。旧平面的真实预测因奇性为零。两时间任意系数均保留完整偶母反射 Gram。四词的名义工作下端为 \(0.00023370,0.00092396\)，双环乘积扣两项线性单环后的独有下端仍为零。两盒同裸耦合及格距，自由场常数与指定相的连续性有各自假设。[统计原表](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ee65e86232d8e5a03a5726591d99e18437626d87/research/odd-physical-2026-12-04/math_tools/handoffs/2026-12-04/odd-physical/MEASURE.md)
- **third-shear-gate，ff944378。** 母为两墙条件体积剪切 \(m_i=E[M_{\rm vol}(t+i)\mid Y]\)，\(D_c=\|m_c\|^2\) 保体积归一，\(1/\sqrt L\) 只把响应换成层词。冻结相消方向的第三响应和旧成本门槛容许零。两盒反向弧的 \(10^{-209},10^{-259}\) 下端只在同工作事件中排该方向分母为零。热迹的 \(x^{N-8}\) 与 \(S_2-s(1+s^{N-4})S_1\) 可复核。下界不随圆长或细化一致。空间旧成本与一步真空时间创新各需自己的观测几何和成本，热圆转成真空 \(P^iv\) 仍需误差。正高斯模型对给予区间相容性，未判定 Wilson 真值。[数学原表](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ff9443786f0309aa00754264dd4137344aff6eeb/research/third-shear-gate-2026-12-04/math_tools/handoffs/2026-12-04/third-shear-gate/MATH.md)

## 真空同源母 Gram 给原读边域的表示尾

设有限空间普通真空的全片边变量为 \(X\)、站态为 \(\pi=\psi^2\,dX\)，\(P\) 为 Perron 变换后的归一物理一步转移。真实可读边集为 \(J\)，真实旧边集为 \(A\subset J\)，两条件投影为 \(Q_J,Q_A\)，令 \(\mathcal R=Q_J-Q_A\)。选择确实读取各指定原边的域，或其由规范不变字生成的等价域。规范变换逐边作用，两个条件投影保原源的规范不变性。如实际协议只读更小的代数，必须使用实际字典，不可照搬以下有限化。定义
\[
 M=e^{-\delta H}M_-,\quad D=M^*M,\quad D_-=M_-^*M_-,\quad N=S M,
 \quad \delta/a\in\mathbb N,\quad\delta\ge a.
\]
固定整个 \(M\) 的源、时间、位移和被冻结的系数。\(S\) 与转移对易，记 \(s_0=\|S\|\)。奇差可用 \(S=U^s-U^{-s}\)，\(s_0\le2\)，原母自身可取 \(S=I\)。要求在冻结的全部系数空间上付
\[
 D_-\preceq B D. \tag{1}
\]
这是完整、同系数的更早真空反射 Gram 预算，可以用 \(B\underline D-\overline{D_-}\succeq0\) 验证。逐列比值不能支付弱相消组合，复算给精确反例。由谱定理、不设正谱底，
\[
 \|1_{(\Lambda,\infty)}(H)Nc\|^2\le s_0^2 B e^{-2\delta\Lambda}\,c^*Dc. \tag{2}
\]

**墙分数的逐链导数。** 在时间规范代表中取 \(T(x,y)=M_{\rm mag}(x)\exp(\beta\sum_e x_e\cdot y_e)M_{\rm mag}(y)\)。每根中央空间边在四张纯空间面中，半磁权给 \(|\nabla_e\log M_{\rm mag}|\le2\beta\)。Perron 方程的对数电核导数至多 \(\beta\)，所以
\[
 \|\nabla_e\log\pi\|_\infty\le6\beta=:L. \tag{3}
\]
这里未做规范投影的代表在规范不变源上与物理切面转移一致。真实边际密度 \(p_J\) 也满足逐链界，因为边际对数分数是完整分数的条件均值。DYN-03 的电核协方差导数给 \(\|\nabla_e Pf\|_2\le\beta\|f\|_2\)。取 \(w=Nc=P[S e^{-(\delta-a)H}M_-c]\)，\(g=Q_Jw\)。对 \(e\in J\) 微分实际条件律，
\[
 \nabla_e g=E[\nabla_e w\mid J]+E[(w-g)\nabla_e\log \pi\mid J].
\]
由 Jensen、条件 Cauchy–Schwarz 和 (1)，
\[
 \|\nabla_e g\|_{L^2(p_J)}
 \le \|\nabla_e w\|_{L^2(\pi)}+L\|w-g\|_{L^2(\pi)}
 \le s_0\beta(\sqrt B+6)\sqrt{c^*Dc}. \tag{4}
\]
这里条件律是正光滑的实际真空边际，未用局部热浴替代。

**加权 \(L^2\) 的有限表示尾。** 写 \(k=|J|\ge1\)，令
\[
 (K_mg)(x)=\int g(xu)\prod_{e\in J}\nu_m(du_e),\qquad
 \nu_m(du)=Z_m^{-1}\left(\frac{1+\operatorname{Re}u}{2}\right)^mdu_{\rm Haar}.
\]
这个正核经 \(y=xu\) 换元，逐边是 \((1+x_e\cdot y_e)^m\) 的 Haar 积分，故输出逐边四元数坐标次数 \(\le m\) 的多项式。左右乘群协变，最高单边自旋 \(m/2\)，见基本表示张量幂。此核一般不保持 \(\pi\)。

令 \(r_e\) 为 \(u_e\) 球面角距。沿 \(x_e u_e^t\) 最短测地线积分并平移变量，用 (3) 控制密度之比，
\[
 \|K_mg-g\|_2\le E_{\nu_m^k}\!\left[e^{(L/2)\sum_e r_e}
       \sum_e r_e\|\nabla_e g\|_2\right]. \tag{5}
\]
为避免指数依赖边数，写 \(\tau=L/2,\ z=\sin^2(r/2)\)。角距的 Haar 权为 \(\sin^2r\,dr\)，所以 \(z\sim{\rm Beta}(3/2,m+3/2)\)，且 \(r\le\pi\sqrt z\)。取 \(\alpha=(m+3)/(2k),\,u=\alpha/(m+3)=1/(2k)\)。由 Beta 矩 \((3/2)_j/(m+3)_j\) 和正幂级数，
\[
 E e^{\alpha z}\le(1-u)^{-3/2},\qquad E[z e^{\alpha z}]\le\tfrac{3}{2(m+3)}(1-u)^{-5/2}.
\]
用 \(\tau r\le\alpha z+\tau^2\pi^2/(4\alpha)\)，并用 Cauchy–Schwarz 控制 \(E[\sqrt z e^{\alpha z}]\)，得到
\[
 E_{\nu_m^k}\!\left[e^{\tau\sum_e r_e}\sum_e r_e\right]
 \le \pi k\sqrt{\tfrac{3}{2(m+3)}}\,
    e^{k\tau^2\pi^2/(4\alpha)}(1-u)^{-(3k+1)/2}.
\]
当 \(m+3\ge45\beta^2k^2\)，前一指数至多一，\(-\log(1-u)\le2u\) 给后一项的对数至多二，故 (5) 由 \(100 k\max_e\|\nabla_e g\|_2/\sqrt{m+3}\) 上控。

**实际旧层和同一分母。** 令 \(\mathcal V_m(J)\) 是规范不变、逐边度数 \(\le m\) 的原域词，\(\mathcal S_m=(I-Q_A)\mathcal V_m(J)\) 是 \({\rm ran}(\mathcal R)\) 中的有限维空间。对任意 \(c\)，\((I-Q_A)K_mQ_JNc\) 是其一元素。由 (4)–(5) 和正交勾股，
\[
 \boxed{0\preceq N^*\mathcal R N-N^*\Pi_{\mathcal S_m}N
 \preceq
 \frac{10^4 k^2s_0^2\beta^2(\sqrt B+6)^2}{m+3}\,D.} \tag{6}
\]
若实际测量用核上控旧预测，需要另保留它的旧成本预算。精确 \(Q_A\) 的扣除虽未必仍是低表示多项式，但由预置有限多项式经线性映射产生，仍是实际 \(J\) 内的有限空间。若所求是 \(T/R^2\) 放大的份额，需把式 (6) 的系数压到预定余量乘 \(R^2/T\)。逐边度数只需按 \(k,\beta,\sqrt B,s_0\) 和精度倒数取多项式，尾界无 \(s^{-k_{\rm loop}}\) 之类的周长因子。字典的维数上端仍为 \([\sum_{l=0}^m(l+1)^2]^k\)，给定原 \(J\) 的实际非零响应、经济子字典和相对统计误差仍待支付。

**按原矩验收。** 若取一组预置原域词 \(v_j\)，令 \(G_{ij}=\langle v_i,v_j\rangle-\langle Q_Av_i,Q_Av_j\rangle\)，\(C_{ji}=\langle v_j,N_i\rangle-\langle Q_Av_j,Q_AN_i\rangle\)。第二项在同一真实旧边配置下抽两份条件独立臂读交积，当前分母 \(D\) 和较早的 \(D_-\) 则用完整反射墙的两臂交积。每张表按各自原时距分别付热圆到真空误差。给任意冻结系数矩阵 \(Y\)，配方得到可核下端 \(C^*Y+Y^*C-Y^*GY\)。若这条的同时下端达到要求，实际 \(\mathcal R\) 至少同样可见。若核验的是整个 \(\mathcal S_m\) 的投影，则式 (6) 额外给离实际最佳值的上方余量。仅验少数候选字只得到它们给出的下端。

较早 Gram 若缺失，可把 \(e^{-hH}N\) 用作明确近似，\(h\ge a\)。写 \(D(s)=M^*e^{-sH}M\)，时间误差在矩阵序上由 \(s_0^2[D(0)-2D(h)+D(2h)]\) 上控，三张表均与原完整 \(D(0)\) 比较。此时 (4) 中可用 \(s_0\beta(1+6)\sqrt{c^*D(0)c}\)。把时间误差的相对平方根与表示尾的平方根相加再平方，供选用此路线时核价。所有证明允许物理谱触及零，也允许同一个源的绝对物理范数随细化变小。

## OS 配对及可验证局限

正半路径离反射墙至少一格，且所有释放边的 plaquette 邻居仍在此半路径时，精确 \(E[F\mid\mathcal F]\) 向所有外域测试保原配对，故保整个 OS 向量。从外域条件再投到完整墙或 \(J\) 的塔式等式亦保持同源。单边 multihit 保留 staple 的长度系数 \(u(r)\)。重新投回 SU(2) 得到的是另一随机变量。共享释放边的原联合乘积需联合积分，只有相应条件独立的边集或两反射臂才可直接乘条件均值。跨越反射墙的中央 multihit 不能直接声明为原 \(J\) 读者。数值上把逐边近似均值夹到范数球 \(s\)，积的确定性绝对误差至多 \(s^{k-1}\sum_i\epsilon_i\)，弱方向仍需除原同源范数，交叉条目按实际冻结系数合计。[分层积分原文](https://arxiv.org/pdf/hep-lat/0108014)

四维 Wilson flow 同时跨时间和空间，原文的平滑尺度与 heat kernel 没有原反射支架保证。只在一片实施的空间厚化可以作为新的可测字，还需同源匹配和实际成本。[Wilson flow 原文](https://arxiv.org/pdf/1006.4518)

- **全部低带可见但 \(J\) 完全盲。** 在四站空间周期放独立的可见、隐蔽两类正可逆二态链。偶母 \(P^n Z_0=\lambda^n Z_0\)，\(S=U-U^{-1}\) 给奇子 \(\lambda^n(Z_1-Z_3)\)。让 \(J\) 读全体可见符号及 \(Z_0\)，\(A\subset J\)。全墙奇子平方等于 \(2D\)，\(D_-/D=\lambda^{-2}\)，正物理低能为 \(-a^{-1}\log\lambda\)，而 \(Q_JN=0\)。时间缓冲和保域表示截断都没有制造缺失的配对。
- **绝对缩放与相对低带权重。** 取 \(a=1/n,\lambda_n=1-1/n,\epsilon_n=2^{-\lfloor n/4\rfloor}\)，两正可逆二态链的标准特征函数 \(u,z\) 分属一步本征值 \(\lambda_n,\epsilon_n\)。裸源 \(v_n=\epsilon_n u+z\)，其平方 \(1+\epsilon_n^2\)，一步后的平方 \(\epsilon_n^2(\lambda_n^2+1)\)。固定物理缓冲一的 \(P^nv_n\) 仍有渐小的绝对平方，却有趋于一的低能权重。若 \(u\) 的原系数为零，缓冲只会保留高能部分。物理同源 Gram 比值可抵消共同缩放，绝对测量误差必须仍跟着该尺度。

check.py 重放有理有限模型与一项非均匀边际的表示估计。本文没有新 Wilson 链，未认证细化下的真空相对母 Gram 或原场的规定域下端。
