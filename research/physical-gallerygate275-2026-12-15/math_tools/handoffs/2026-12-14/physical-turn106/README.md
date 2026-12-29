# 第 106 轮　同一频带内选择斜切，兼读两根旁观轴

在[普通、斜轴共同形状表](../../2026-12-13/physical-angle88/AUDIT.md)上工作。
沿用完整 Gauss 空间、原裸参数、同一无限四体积减法和两次物理提取。
每组有限有理比较先在共用合法格上作完。下文的能量、分母和筛选次数
都在表已经形成以后选择。没有令斜切分母跟随原格距发散。

**结论。** [第 88 轮 (2)–(3)](../../2026-12-13/physical-angle88/PACKET.md)
中异常动量触发真伴随态的幂次从 \(7/4\) 降到 \(3/2\)。
同一斜切可以保留两根旁观轴的整个余类分布，误差按总热权计算一次。
追踪任一预先指定的极小余类时，允许输出空间有有理倾斜即可取消模数费用。
限定输出仍为矩形时，本文只给有限模数的结论。第 7 节另给随能量和动量变化的窄带估计。尚未得到绝对动量的线性锥。

## 1　可直接使用的矩形结论

固定普通空间 \(x,y,z\) 在正紧集，动量整数写成 \((m,\mathbf h)\)，
\(\mathbf h\) 包括 \(y,z\) 两个分量。时间物理单位下首根归一能量为 \(E_j\)。
斜坐标 \(u=t+x,v=x-t\) 不除 \(\sqrt2\)。记 \(A\ge0\) 为
[短时对数迹](../../2026-12-13/physical-shift87/SECOND.md)中允许的对数幂，置
\[
 R(E)=(1+E)^{1/4}(1+\log(2+E))^{-A/4},\qquad
 L(E)=(1+E)^{3/2}(1+\log(2+E))^{A/2}.
\]
采用[第 90 轮 (N3)–(N4)](../../2026-12-13/physical-infra90/WEYL.md)
及其上游输入时可取 \(A=0\)。该页在正紧形状盒上给普通热迹共同上端，
再用 SECOND (7) 和对数凸性给斜轴同阶上端。以下也能只用较早的带对数界。

给正整数 \(p\)，\(0<\epsilon<1/4\)。存在 \(c,C,E_0>0\)，
只依赖固定参数、紧盒与上述预算。若 \(E\ge E_0\)，普通谱中一态满足
\(E_j\le E\)，\(m>0\)，且有整数 \(J\) 满足
\[
 (J,p)=1,\qquad 1\le J\le c R(E),\qquad m\ge C J L(E),
\]
则在斜空间 \(V=2p x,y,z\) 有一态满足
\[
 \left|n/(2p^2m)-1\right|\le\epsilon,\qquad
 E^D\le (1+\epsilon)p E,\qquad
 \mathbf h^D\equiv p\mathbf h\pmod J .                         \tag{1}
\]
斜轴的旁观标记在此式只需是真实 \(J\) 阶平移角色。取 \(J=1\) 已改进幂次。
再作一次斜切，两个分子之积为 \(d\)，则对每个固定 \(d\)，相应常数调整后有
\[
 x'=2d x,\qquad |m'/(4d^2m)-1|\le\epsilon,\quad
 E'\le(1+\epsilon)2d E,\quad \mathbf h'\equiv d\mathbf h\pmod J .
                                                                  \tag{2}
\]
此处 \((J,d)=1\)，其余条件照前。第二次用上一次的能量上端作窗口，
新坐标 \(u+v=2x,\ v-u=-2t\)，故输出周长除二、能量乘二。
同一旁观位移在这两次换坐标中不缩放。取负 \(m\) 时反射待验空间轴。
这两个式子约束高动量异常在同一表上的伴随谱，不能由此否定异常。

## 2　共格换轴与两种旁观读法

取大整数 \(Q\)，考虑 \(Q\le q\le2Q,\ (p,q)=1\)。令
\[
 T=px/Q,\quad \tau_q=Q/q,\quad U_q=x/q,\quad V=2p x,\qquad
 b_j=T E_j,\quad \omega_j=2\pi p m_j/Q,\quad M=2\pi p m/Q .
\]
改变普通时间为 \(T(\tau_q+s)\)，位移为 \(-Ts\)，
另两轴同时平移各自周长的 \(\boldsymbol\theta\)。
在斜坐标取周期换基的两行 \((a,b),(-q,p)\)，\(ap+bq=1\)。
旁观坐标以下均以各自周长为一。精确地得到
\[
 \begin{split}
   &(U_q,\ \phi_q(s)V_s,\ a\boldsymbol\theta),\qquad
     (0,\ V_s,\ -q\boldsymbol\theta),\\
   & V_s=V(1+s/\tau_q),\qquad
       \phi_q(s)=\frac{1}{2pq(1+s/\tau_q)}-\frac aq .
 \end{split}                                                       \tag{3}
\]
另两根纯旁观周期保留。\(U_qV_s/2=xT(\tau_q+s)\)，
\(\phi_q'(0)=-1/(2pQ)\) 与 \(q\) 无关。可取 \(s\) 有理先共格，
给 \(u/a_{\rm lat},v/a_{\rm lat}\) 保留同奇偶约束，随后用实连续性。
其中 \(a_{\rm lat}\) 是格距。**旁观位移不改变 \(\phi_q\)。**
若要求第二根仍是纯 \(v\) 周期，必须有 \(q\boldsymbol\theta=0\bmod1\)。

* 对 \(\boldsymbol\theta=\mathbf k/q\) 作二维 Fourier 投影。
  旧谱中 \(\mathbf h_j=\mathbf r\bmod q\) 正好对应斜谱中
  \(\mathbf h_i^D=p\mathbf r\bmod q\)。同理 \(J\mid q\)
  时可只用 \(\mathbf k/J\)。所以原端若固定一个模 \(J\) 的子表，
  在 \(J\) 的所有合格倍数上都能用同一份源权。
* 给定有限个候选 \(q\)，另取 \(\mathcal J\) 为所有这些 \(q\) 的公倍数，
  还可以包含任意预先指定的模数。源端只保留
  \(\mathbf h_j\equiv\mathbf r\bmod\mathcal J\)。
  令 \(D_q=\mathcal J/q\)，写
  \(\boldsymbol\theta=(\boldsymbol\eta+\mathbf k)/q\)，
  \(\boldsymbol\eta\in\{0,\ldots,D_q-1\}^2/D_q\)，
  \(\mathbf k\in\{0,\ldots,q-1\}^2\)。
  目标空间倾斜为 \(\boldsymbol\beta=-\boldsymbol\eta\)。
  沿 \(v\) 走一周时应同时沿旁观轴移动 \(\boldsymbol\beta\)。
  记纯 \(v\) 位移 \(\phi V_s\) 的相位为 \(e^{2\pi i\ell\phi}\)，
  旁观轴的 \(\mathcal J\) 阶角色为 \(\boldsymbol\rho\bmod\mathcal J\)。
  则
  \[
       \ell\in D_q^{-1}\mathbb Z,\qquad
       \ell+\boldsymbol\rho\cdot\boldsymbol\beta\in\mathbb Z .
                                                                  \tag{4}
  \]
  按 \(\mathbf k\) 投影后保留 \(\boldsymbol\rho\equiv p\mathbf r\bmod q\)，
  再对 \(\boldsymbol\eta\) 取平均。余相位为
  \(e^{2\pi i(a\boldsymbol\rho-\mathbf r)\cdot\boldsymbol\eta/q}\)。
  它的模为一，但不能在恒等式中直接删掉。

具体地，令 \({\cal S}\) 是上述任一种源子表，也可以是整表。
记 \(B\) 为普通真空首指数，\(d_{\ell,\boldsymbol\rho}^{\boldsymbol\beta}(U,V_s)\)
为该斜标记下未除首根的热迹。用 \(\operatorname{Av}\) 表示上文的平均，
矩形读法只有一项、余相位 \(\xi=1\)。则
\[
 \begin{split}
 f_q(s)&=\sum_{j\in{\cal S}} e^{-(\tau_q+s)b_j-i\omega_j s}\\
 &= e^{-T(\tau_q+s)B}
 \operatorname{Av}\!\!\sum_{\ell,\boldsymbol\rho\ {\rm 保留}}
 \xi_{\boldsymbol\rho}\, d_{\ell,\boldsymbol\rho}^{\boldsymbol\beta}(U_q,V_s)
                         e^{2\pi i\ell\phi_q(s)} .
 \end{split}                                                       \tag{5}
\]
这里 \(\xi_{\boldsymbol\rho}\) 也可依赖当前 \(\boldsymbol\eta\)。
(5) 只在实 \(s\) 使用。移线时只延拓右边单个扇区的振幅和显式相位。

## 3　倾斜截面的分母无关预算

本节也补足 (4) 的标记。对每个固定有理 \(\boldsymbol\beta\)，
用 \(u\) 作正时间，空间周期
\((V,\boldsymbol\beta)\) 及两根旁观整轴。
[斜反射](../../2026-12-13/physical-shift87/DIAGONAL.md)
在纯空间商格上仍逐面成立，穿过斜切的半面、同侧面及层上 Haar 积分均按该商格搬运。
沿 \(v\) 换时间，无 \(u\) 缝的扭空间变成旁观轴的真实时间缝。
所以未除首根的无插入斜迹在复周长处满足
\[
        |D^{\boldsymbol\beta}(U,\zeta)|\le D(U,\Re\zeta).
                                                                  \tag{6}
\]
对有理纯 \(v\) 位移比例 \(r/k\) 及有理旁观时间缝 \(\mathbf c\)，
约分后沿 \(v\) 读时间为 \(V/k\)，其空间包括
\((kU,k\mathbf c-r\boldsymbol\beta)\)。先删新时间缝，
再沿 \(u\) 删剩余空间倾斜，得复模上端 \(D(kU,\Re\zeta/k)\)。
固定 \(k\) 后代入 \(U=j\eta_0\) 至多为 \(C_{k,\eta_0}^{j+1}\)。
据此按[有限群和谱簇提取](../../2026-12-13/physical-shear86/SEAM.md)
保留各有理位移角色，按[实支接续](../../2026-12-13/physical-shift87/LABELS.md)
保留每个有限群的联合标记。仅需可数个有理扭转，允许同表细提取。

为了认出纯 \(v\) 角色，不用先假设倾斜空间上的连续旋转。
固定空间 \(V,\boldsymbol\beta\)，令 \(D_0\boldsymbol\beta\) 整。
在 \(U/V\) 为有理数时，插入纯 \(v\) 位移 \(U\)，把
\((U,U,0),(0,V,\boldsymbol\beta)\) 换回普通轴，得到
\[
 D^{\boldsymbol\beta}_{U/V,\,0}(U,V)
     = Z_{-V/(2U),-\boldsymbol\beta}(V/2,U;y,z).
                                                                  \tag{7}
\]
右边沿 \(U\) 连续，由[普通整数角色](../../2026-12-13/physical-shift87/INTEGER.md)
及[联合标记](../../2026-12-13/physical-seed89/PLANES.md)。
取 \(U_0=D_0 V\)，此时左边是无插入正迹。
当 \(U=U_0+\delta V\)，有理 \(\delta\to0\)，
每项实部损失 \(e^{U\Lambda_i}(1-\Re\chi_i(\delta))\ge0\)，
总损失由 (7) 和无插入迹连续性趋零。故每条有限能级角色在零点连续。
它的周期是 \(D_0\)，所以是 \(\ell\in D_0^{-1}\mathbb Z\)
的普通圆角色。空间整周期给 (4) 的第二式。
这一步利用了随纯位移自由改变斜时间，旁观角色只需保留到有限阶。

最后在 (6) 上作[余类行列式分拆](../../2026-12-13/physical-shift87/COMPLEX.md)。
在较大复矩形上，普通未分拆行列式的 Newton 递推只花
\(\max(1,\sup D(\eta_0,\Re\zeta))^j\)，实底边多 \(1/j!\)。
分拆后的各因子可有依赖所有分母的指数常数，但有同一调和测度下端 \(\gamma\)。
取固定整数 \(l_0>1/\gamma,\ \eta_0=U_q/l_0\)，
各因子在 \(l_0\) 阶的对数系数由倒根的 \(l_0\) 次幂和给出。
**全部因子的倒根合起来只计一次未分拆的倒根。**
再把纯 \(v\) 角色模数增大，按
[PACKET (4)](../../2026-12-13/physical-angle88/PACKET.md)
先对有限个不同标记取极限，再取有限集的上确界。
因而在 \(V_s\) 的固定复邻域，
\[
 \sum_{\ell,\boldsymbol\rho}|d_{\ell,\boldsymbol\rho}^{\boldsymbol\beta}(U_q,V_s)|
    \le \exp[C(1+Q^3(1+\log Q)^A)] .                              \tag{8}
\]
此式对每个 \(\boldsymbol\beta\) 单独成立，常数与它和 \(\mathcal J\) 无关。
相同的实支论证由 (6) 及 [SECOND (9)](../../2026-12-13/physical-shift87/SECOND.md)
给 \(|\Lambda_i'(V)|\le C(B_*-\Lambda_i(V))\)，
其中 \(B_*\ge1\) 是较大实紧区间上所有斜空间共同的首指数上端加一。
它可由 \(D(1,V)\) 选取。若某截面极限没有有限热根，相关和取零。
写 \(G_i=B_*-\Lambda_i(V)\)，则真空归一能量 \(E_i^D\le G_i\)。
不需要对倾斜空间先有统一的真空下界。

## 4　同一频带上选择许多个好分母

设候选分母组成递增列 \(\mathcal Q\)，共 \(N\) 个，
相邻 \(\tau_q\) 的距离至少 \(c_0/N\)，且 \(N\le 2Q\)。
例如取 \(q\equiv1\bmod p\) 及 \(J\mid q\)，此时 \(N\asymp_p Q/J\)。
以下先令 \({\cal S}\) 与 \(q\) 无关，并含指定的 \(m\)、能量至多 \(E\) 的一项。
定义
\[
 H=1+T E+ Q^3(1+\log Q)^A,\qquad
 M\ge C_0 H^2/N,\qquad K=\kappa M^2/H .                           \tag{9}
\]
以下常数先按固定形状盒、\(p\)、带宽 \(0<\delta<1/4\)、
损失 \(0<\alpha<1/8\) 和 \(c_0\) 选取，与 \(Q,N,J,\mathcal J\) 无关。
最后取 \(C_0\) 足够大。规定 \(N\ge 8/\alpha\)。

取充分大的固定 \(A_0\)。在 \(j\in{\cal S},\ b_j\le A_0 H\) 上令
\[
 w_j(\tau)=\exp\{-\tau b_j-(\omega_j-M)^2/(4K)\},\qquad
 A(\tau)=\sum w_j(\tau),\qquad
 \mu(\tau)=\frac{\sum b_j w_j(\tau)}{A(\tau)} .
\]
有 \(A_q=A(\tau_q)\ge e^{-H}\)，\(\mu'=-\operatorname{Var}_\tau b\le0\)。
所以除至多 \(\alpha N\) 个分母外，两侧邻点存在且
\[
       \mu(\tau_{q_+})-\mu(\tau_{q_-})\le C_\alpha A_0 H/N .
\]
这里 \(q_\pm\) 表示前后邻项，全部两步增量之和至多 \(2 A_0 H\)。
对好分母，以上述 \(w_j/A_q\) 为概率，
\[
 \begin{split}
 \Pr_q(b>\mu(\tau_{q_+})+u)&\le e^{-c_0 u/N},\\
 \Pr_q(b<\mu(\tau_{q_-})-u)&\le e^{-c_0 u/N}.
 \end{split}
\]
例如第一式用 \(\mathbb E_q e^{(\tau_q-\tau_{q_+}) b}
=A(\tau_{q_+})/A_q\)，再积分 \((\log A)'=-\mu\)。
因此令 \(b_0=\mu(\tau_q)\) 后
\[
            \mathbb E_q|b-b_0|\le C_\alpha(H/N+N)
                                  \le C'_\alpha H/N .             \tag{10}
\]
这一步不要求每条能量支的动量接近 \(M\)，只要求同一频带的正权在所有测温点共用。
每次改变 \(q\) 都重新投影某个指定的模 \(q\) 余类，会破坏这里的单调性。

## 5　高斯积分保留源热权

取固定小 \(r>0\)，其选择见下一节。对好分母计算
\[
 I_q=\sqrt{K/\pi}\,\Re\int_{-r}^{r}
            e^{-K s^2+b_0 s+i M s} f_q(s)\,ds .
\]
在截断能窗内补全实线，每一项恰为
\[
 w_j(\tau_q)\exp\{(b_j-b_0)^2/(4K)\}
       \cos\!\left(\frac{(b_j-b_0)(\omega_j-M)}{2K}\right).        \tag{11}
\]
这里要保留能量和动量的乘积相位。补全实线只用于截断窗。
由 \(H^2/K\le N^2/(\kappa C_0^2 H)\)，指数因子至多二，
\(K/H\to\infty\) 随 \(Q\to\infty\) 一致成立。
普通短迹给 \(\sum e^{-b_j/8}\le e^{C H}\)。
补出的 \(|s|>r\) 绝对和至多 \(C e^{CH-Kr^2/4}\)。
对 \(b_j>A_0 H\)，原积分区间若 \(r\le 1/8\)，则
\(\tau_q+s\ge3/8\)，先用 \(e^{-b_j/8}\) 求和，
余项连同高斯核的 \(e^{b_0^2/(4K)}\) 至多 \(2 e^{-A_0 H/4}\)。
预先取 \(A_0\) 足够大，两类误差可小于 \(\alpha A_q/8\)。

在 \(|\omega_j-M|>M\) 上，截断高斯权总和至多
\(e^{CH-H/(4\kappa)}\)。选 \(\kappa\) 充分小可使此区损失小于 \(\alpha A_q/8\)。
在其余部分，(11) 相对 \(w_j\) 的负损失由 \(2|1-\cos v|\le2|v|\)
控制。按 (10) 求和，除以 \(A_q\) 后最多
\[
           \frac{M}{K}\,\mathbb E_q|b-b_0|
                  \le \frac{C'_\alpha H^2}{\kappa MN}.             \tag{12}
\]
所以 \(C_0\) 足够大时 \(I_q\ge(1-\alpha/2)A_q\)。
同一计算还表明，若把源子表再划成任意有限个不交组，
保持 \(b_0\) 不变，各组负损失的正部之和仍至多 \(\alpha A_q/2\)。
这里利用的是逐项损失上端，不需要逐组重新选择好分母。

## 6　带外移线与矩形结论

记 \(I_m=\{\ell:|\ell-2p^2m|\le2\delta p^2m\}\)。
右端相位为 \(M s+2\pi\ell\phi_q(s)\)，在 \(s=u+i v\) 上的虚部为
\[
 v\left(M-\frac{\pi\ell}{pQ((1+u/\tau_q)^2+(v/\tau_q)^2)}\right).
                                                                  \tag{13}
\]
若 \(\ell\notin I_m\)，取小 \(r\) 使 \(|u|,|v|\le r\) 时括号定号，
绝对值至少 \(c_\delta M\)。按符号分两组移至
\(|v|=\gamma H/M\)，对每一振幅使用 (8)。水平边的总贡献至多
\[
          C\exp\{C H+\kappa\gamma^2H-c_\delta\gamma H\}.
\]
这里实向高斯积分的 \(e^{b_0^2/(4K)}\le2\) 已计入。
竖边不需振荡衰减，总贡献至多
\(C\sqrt K\,(\gamma H/M)\exp\{(C+A_0r+\kappa\gamma^2)H-Kr^2\}\)。
固定 \(r,A_0\) 后先取 \(\gamma\) 大，再把 \(\kappa\) 缩小，
最后选 \(C_0\)。于是两者之和至多 \(\alpha A_q/2\)。
不同扇区的绝对和先按 (8) 支付，再作 \(\operatorname{Av}\)，
没有乘上旁观轴分母。

在 \(I_m\) 内沿实线取绝对值。再缩小最初的 \(r\)，由第 3 节
\(B_*-\Lambda_i(V_s)\ge (1-\delta)G_i\)；
高斯积分至多二，且首指数及裸减法剩余因子一致有界。于是
\[
 (1-\alpha)A_q \ \le\
 C\,\operatorname{Av}\!\!
       \sum_{\substack{i\ {\rm 保留}\\\ell_i\in I_m}}
                            e^{-(1-\delta) U_q G_i}.             \tag{14}
\]
在整表上选择好分母后，再按模 \(q\) 的所有旁观余类 \(\mathbf r\) 分组。
写 \(A_q(\mathbf r)\) 为相应源权，\(Y_q(\mathbf r)\) 为 (14) 右边
去掉 \(C\) 后的矩形热和，限制 \(\mathbf h_i^D=p\mathbf r\bmod q\)。
由于不同余类对应不交的斜标记组，(8) 的总和仍用一次。
故同时有
\[
       \sum_{\mathbf r\bmod q}
       (A_q(\mathbf r)-C Y_q(\mathbf r))_+\le\alpha A_q .         \tag{15}
\]
(15) 允许极小余类失去全部权重。为保留指定余类，应用前两节的固定子表选择。

现取 \(Q=\lfloor c_* R(E)\rfloor\)。若所有保留的带内态都满足
\(E_i^D>(1+\epsilon)p E\)，在 (14) 右边留出 \(\rho U_q\) 求和，
其中 \(\delta,\rho>0\) 小到
\((1-\delta-\rho)(1+\epsilon)>1+\epsilon/2,\ \delta\le\epsilon\)。
由 (6) 和斜短迹，上端为
\[
 C\exp[-(1+\epsilon/2)\tau_q T E+
                       C_{\rho,p}(1+Q^3(1+\log Q)^A)] .
\]
先取 \(c_*\) 小，后面正项不超过 \(\epsilon\tau_q T E/4\)，
和 \(A_q\ge e^{-\tau_q T E}\) 矛盾。
在矩形时取所有 \(q\equiv1\bmod p,\ J\mid q\)，
\(N\asymp_p Q/J\)，(9) 要求 \(m\ge C J H^2\)。
由于 \(H^2\asymp L(E)\)，得到 (1)。
在倾斜读法上只取 \(q\equiv1\bmod p\)，\(N\asymp_p Q\)。
故 \(m\ge C L(E)\) 时，**任意预先指定的源旁观余类**，
只要含所验源态，就能进一步收紧到模 \(\mathcal J\) 下含这项的子类，
再得 (14) 和上述能窗内的真目标。
甚至可令 \(\mathcal J>\max_{b_j\le A_0 H}|\mathbf h_j-\mathbf h|_\infty\)，
该最大值有限。于是 (14) 左边的截断权恰好只计
\(\mathbf h_j=\mathbf h\) 的精确旁观动量，截断外仍按第 5 节的总尾界处理。
目标具备 (4) 和 \(\boldsymbol\rho\equiv p\mathbf h\bmod q\)，
未得到模 \(\mathcal J\) 的目标余类，更不能默认 \(\boldsymbol\beta=0\)。


## 7　收窄频带，给出能量的加法余量

采用第 90 轮的 \(A=0\) 输入。固定 \(p\) 和紧形状盒，给足够大的 \(E\)，
取 \(J\) 与 \(p\) 互素。有固定常数 \(C_1,C_2\)，若
\[
       C_1 J\le Q\le E^{1/4},\qquad
       m\ge C_1 J E^2/Q^2,\qquad
       W=J E^2/Q^2+\sqrt{mE},
\]
则 (1) 的矩形伴随态可选成
\[
 \boxed{\quad
      |n-2p^2m|\le C_2 W,\qquad
      E^D\le pE+C_2\{Q E^{3/4}+ E W/m\},
      \qquad\mathbf h^D\equiv p\mathbf h\bmod J .
       \quad}                                                     \tag{16}
\]
例如固定 \(J\)，\(m\ge E^3\) 时可取固定大 \(Q\)，
带宽为 \(O(\sqrt{mE})\)，能量的加法余量为 \(O(E^{3/4})\)。
若只知 \(m/(JE^{3/2})\to\infty,\ J=o(E^{1/4})\)，取
\(Q\) 为 \(C_1 J+ E^{1/4}(J E^{3/2}/m)^{1/3}\) 的向上取整，
两种相对误差均趋零。

证明仍取 \(q\equiv1\bmod p,\ J\mid q\)，固定 \(\alpha\)。
此时 \(N\asymp_p Q/J,\ H\asymp E/Q\)。用固定大 \(C_3\) 定义
\[
       F=C_3\max\{H^2/N,\sqrt{MH}\},\qquad
       K=\kappa F^2/H,\quad r=c F/M,\quad |v|=\gamma H/F .
\]
先取小的绝对 \(c\)。在 \(|u|,|v|\le r\) 中，
\((1+u/\tau_q)^2+(v/\tau_q)^2=1+O(c F/M)\)。
带外现取 \(|M-\pi\ell/(pQ)|>F\)，(13) 括号与该差同号且绝对值
至少 \(F/2\)，只需 \(F/M\le1/4\)。
先取 \(\gamma\) 充分大、\(\kappa\) 充分小，再增大 \(C_3\)。
因 \(F^2\ge C_3^2 MH\)，有 \(\gamma H/F\le r\)，且
\[
          K r^2\ge \kappa c^2 C_3^4 H .
\]
所以补线和竖边仍有需要的指数余量。高斯远尾现指
\(|\omega_j-M|>F\)，仍花 \(e^{CH-H/(4\kappa)}\)。
(12) 中的 \(M/K\) 改成 \(F/K\)，损失至多
\(C'_\alpha H^2/(\kappa FN)\)。\(N^2/H\) 有界且趋零，
即使 \(Q\) 固定也成立。最后增大 \(C_1\)，使 \(N\ge8/\alpha\)，
\(F/M\le1/4\) 以及下面实支估计中的 \(C r<1/4\) 同时成立。
这给 (14) 的窄带版，指数系数 \(1-\delta\) 改为 \(1-Cr\)。
整数半宽 \(pQF/\pi=O_p(W)\)。

为读出能量，取 \(\sigma=c_1 Q E^{-1/4}\)，固定 \(0<c_1<1/8\)。
若带内全体 \(G_i>D\)，窄带热和至多
\(\exp[-(1-Cr-\sigma)U_qD+C_{c_1,p}E^{3/4}]\)，
因为 \(\sigma U_q\asymp E^{-1/4}\)。
与 \(A_q\ge e^{-pU_q E}\) 比较并用 \(U_q^{-1}=O(Q)\)，
得到某项 \(G_i\le pE+O(rE+Q E^{3/4})\)，即 (16)。
这里 \(F/M=O_p(W/m)\)。固定大 \(Q\) 时，(9) 的 \(H\) 仍随 \(E\)
无界增大。此时移线只需正时间紧集的上端，能量的加法余量仍用短迹上端。

## 8　反向检验与复算

* \(p=1,\ q=3,\ \boldsymbol\theta=(1/5,0)\) 时，第二根空间周期的旁观分量为
  \((-3/5,0)\)。若旁观角色是 \((1,0)\)，则可有
  \(\ell=3/5\) 并满足周期条件。把 \(\ell\) 当作整数已不合周期格，
  也不能用矩形热谱替换相应的斜空间谱。此例只检验换基。
* 如果只用一个分母，取 \(b-b_0=2K\pi/(\omega-M)\) 且
  \(\omega\ne M\)，(11) 的余弦等于负一。
  仅凭高斯实轴非负无法保留源热权。(10) 控制的是同一频带中整批负损失。
* (15) 对不交余类的总误差不依赖余类数。若动量很大的态全在微小余类，
  这条总误差估计本身不保证有相应的矩形伴随态。单个态的 (1) 有独立门槛。

从项目根运行只读命令

~~~sh
python3 -B math_tools/handoffs/2026-12-14/physical-turn106/check.py
~~~

脚本只用标准库。有限有理核验包括共格周期、倾斜角色、旁观 Fourier 投影、
各分母下相同的驻相位置、累积能量变化及阈值幂次。
另用确定性数值积分核对 (11) 的符号及余量。这些是算术与有限样本复核。
本次得到 2904 组周期相位、15525 组余类、4 个内点均值、20 组幂次和 2382 组窄带检验，
Fourier 与高斯的最大浮点绝对误差分别约为 \(3.51\times10^{-16}\) 和 \(2.78\times10^{-17}\)。
正热谱、极限提取、复延拓和无界能窗上的结论依赖上述纸面证明。
