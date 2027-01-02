# RT · 高斯补读、后验重抽与时间边界的联合检验

**PROVED-DRAFT。** 在原始有限周期 Wilson 律证明 RT1–6。物理尺度的结论有明确的热迹条件。没有证出慢部分的统一上界。这里的步数 k 是人为构造的可逆链步数，和物理时间 h、格距、传递矩阵谱隙是不同的量。

## RT1 · 只从左侧生成链，给远端留下的 Dirichlet 费用

用 [GT1](GAIN.md) 与 [NS1](../etd60-wilson-cubes-20270102/NOISE.md) 的标架。固定 $c\beta\le t\le\beta$，在本稿取 $s=\beta+1,\ \delta=s-t\ge1$。无需在 s 上选点。令 $X=(x,y), Y=x+y,z=z_t$，先用 $D=W$ 表示对径记录，后面另取 $D=V$。给定 z，记 $\pi_z=\mathcal L(X|z)$，$\nu_z=\mathcal L(D|z)$，
$$
 p_D(X)=\frac{d\mathcal L(D|X,z)}{d\nu_z}(D),\qquad
 f_z(X)=Y-E[Y|z].
$$
在 $z,\nu_z,\pi_z$ 的条件乘积基准下，D 与 X 给定 z 独立。将此律乘 $p_D(X)$ 即得真实律。以下每个关于 p 的平均都指明所用律。补读并重抽为
$$
 X_i\ \longrightarrow\ U_i=\sqrt\delta\,Y_i+G_i\
 \longrightarrow X_{i+1}\sim \mathcal L(X|z,U_i).
$$
后一步使用原始左后验，不保留 D。始于 $\pi_z$。按[辅助变量链的条件期望分解](https://arxiv.org/pdf/0804.0671#page=7)，单步算子 $K_z=T_z^*T_z$，$T_z g=E[g(X)|z,U]$。这是正半定自伴 Markov 收缩。引入
$$
 \mathcal E_D=E_z\int\langle\sqrt{p_D},(I-K_z)\sqrt{p_D}\rangle_{\pi_z}\,d\nu_z .
$$
内积即 $E[\operatorname{Var}(\sqrt{p_D}|z,U)|z]$，这里对链取平均。用 $\sqrt{E[p_D|z,U]}$ 代替最佳常数，只增不减。故 $\mathcal E_D$ 至多真实联合律与给定 $(z,U)$ 后令 X 和 D 独立的律的平方 Hellinger 距离，约定 $H^2=\int(\sqrt p-\sqrt q)^2$。由 $H^2\le{\rm KL}$ 和充分统计量，
$$
 \boxed{\mathcal E_W\le I(X;W|z,U)=I(X;W|z_s)\le 2\Delta.}\tag{RT1}
$$
最后一步用满强度之后的噪声退化顺序及 NS1。这里的 $\Delta=\log Z_{h-1}-\log Z_h$。没有用任意给定 z 的混合界。

## RT2 · 双向噪声，及依赖 D 的方向

设 $M_D(t)=E\|E[f_z|z,D]\|^2$，$M_{D,k}(t)=E\|E[K_z^k f_z|z,D]\|^2$，二者均按真实律。对整数 $k\ge1$，在条件乘积基准下由正谱及 $1-x^k\le k(1-x)$，
$$
 E_{\rm ref}(\sqrt{p_D(X_0)}-\sqrt{p_D(X_k)})^2\le 2k\mathcal E_D.
$$
沿路径相邻两端在给定 $z,U_i$ 时独立同分布。整条含 U 的路径倒序同律。因此正序的 $G_i=U_i-\sqrt\delta\,Y_i$ 是独立标准高斯，倒序的 $G'_i=U_i-\sqrt\delta\,Y_{i+1}$ 也是。两串之间没有独立性要求。给定 z,D，在基准下取任意只读 z,D 的单位向量 v，有
$$
 A=v\cdot(Y_0-Y_k)=\delta^{-1/2}\sum_{i<k}v\cdot(G'_i-G_i),
 \qquad E_{\rm ref}[e^{\lambda A}|z,D]\le e^{2\lambda^2 k/\delta}.
$$
末式对两串用 Cauchy。这里借鉴[正反鞅分解](https://t-kumagai.w.waseda.jp/Cornell-Kuma.pdf#page=23)，两边的实际创新直接由生成律给出。不能先取整个向量的平方和，那会多出 $4m$。

若真实律下 $E[p_D(X)^a]\le C$，$a>0$，设 $\eta=a/(1+a)$。乘 $p_D(X_0)$ 后，Hölder 给
$$
 E_{\rm ref}\{p_D(X_0)\mathbf1_{\delta A^2/(8k)>u}\}
 \le C^{1/(1+a)} 2^\eta e^{-\eta u}=C' e^{-\eta u}.
$$
取 v 为 $E[f_z-K_z^k f_z|z,D]$ 的方向，零时任取。可逆性给这一向量的长度恰为
$\tfrac12 E_{\rm ref}[(p_D(X_0)-p_D(X_k))A|z,D]$。将 A 在 $\delta A^2/(8k)\le u$ 与其补集分开。前一项对两个平方根的和、差用 Cauchy，平方后平均至多 $16 k^2 u\mathcal E_D/\delta$，因为平方根之和的二阶矩至多 4。后一项以两端倾斜概率的平均作 Jensen，再积分上面的尾，至多 $8k C'(u+1/\eta)e^{-\eta u}/\delta$。以三角不等式合并，得
$$
 \boxed{\left|\sqrt{M_D(t)}-\sqrt{M_{D,k}(t)}\right|
 \le 4k\sqrt{u\mathcal E_D/\delta}
 +\sqrt{8k C'(u+1/\eta)e^{-\eta u}/\delta}
 =:\epsilon_D.}\tag{RT2}
$$
同一右侧还控制条件均值向量差的联合二范数。该式没有假定 $M_{D,k}$ 随 k 单调。

## RT3 · 用真实周期迹支付倾斜矩

[SC2](../etd60-wilson-cubes-20270102/SCORE.md) 的 $H_r=\log Z_{(1-r)h}-(1-r)\log Z_h,\ 0<r\le1/2$。把 $z_t$ 由满强度 $z_\beta$ 退化得到。按 [NS2](../etd60-wilson-cubes-20270102/NOISE.md) 的信息密度 J，
$$
 \log p_W(X)=J+\ell_\beta-\ell_t,\qquad
 E e^{J/5}\le e^{2\Delta/5},\quad
 E e^{r\ell_\beta}\le e^{H_r},\quad E e^{-\ell_t}\le1 .
$$
以 Hölder 给 $a=(6+1/r)^{-1}$，$C=\exp(a(2\Delta+H_r/r))$。当 $D=V$ 为 [FL1](../etd62-wilson-stars-20270102/FLOW.md) 的两端真实时间边界，$\ell=h-2d-1$，$H=\log(Z_{2d}Z_\ell/Z_h)$，令 $j_O=\log[p(V|O)/p(V)]$。则 $\log p_V(X)=j_X-j_z$。FL1 给 $E e^{j_X/3}\le e^{2H/3}, E e^{-j_z}\le1$，可取 $a=1/4,\ C=e^{H/2}$。这一步避免为选择 v 假设全方向一致矩母函数界。所用信息密度只在真实联合律下取矩。

## RT4 · 真时间边界 V 也能用同一条链

V 没有 W 的单记录乘积形式，不能照搬 NS1。这里给出一个实际的跨盒热迹输入。用 [SL1](../etd62-wilson-stars-20270102/SLAB.md)，$u=z_\beta/\sqrt\beta$，$V=(a,b)$，并暂将 a 用作端片变量。相对 Haar 及标准高斯底的 $(X,u,V)$ 密度是
$$
 Z_h^{-1}D_0(x,u)D_0(y,u)P^d(x,a)P^d(y,b)P^\ell(a,b).
$$
记 $f_x=\|P^d(x,\cdot)\|_2$，$\psi_x=P^d(x,\cdot)/f_x$，
$g_u=\int D_0(x,u)f_x\,dx$，$k_u=\|(D_0^*P^d)(u,\cdot)\|_2$，$\phi_u=(D_0^*P^d)(u,\cdot)/k_u$。于是 $g\ge k,\ \int g^2\le Z_{2d},\ \int k^2=Z_{2d+1}$。第二式用未投影 $D_0$ 的范数一，第三式用 $P^dP_0P^d=P^{2d+1}$。

将密度中 $\psi_x(a)\psi_y(b)$ 换成 $\phi_u(a)\phi_u(b)$，两因子 $f_x f_y$ 留下。得到不一定归一的密度 q，给定 u 后 X,V 独立。对 $(a,b)$ 积绝对值时，使用 $P^\ell$ 算子范数一。插入中间项 $\phi_u(a)\psi_y(b)$ 后两项代价分别至多 $\|\psi_x-\phi_u\|_2$ 和 $\|\psi_y-\phi_u\|_2$。又
$$
 \int D_0(x,u)f_x\|\psi_x-\phi_u\|_2^2dx=2(g_u-k_u).
$$
两次 Cauchy 给
$$
 \|p-q\|_1\le \frac{2}{Z_h}\int g_u\sqrt{2g_u(g_u-k_u)}\,d\gamma(u)
 \le \frac{2\sqrt{2 Z_{2d}(Z_{2d}-Z_{2d+1})}}{Z_h}=:\rho_d.
$$
此处 p 是原联合密度，使用 $g(g-k)\le g^2-k^2$。用真实 $(X,u)$ 边缘乘 $q(V|u)$ 取代 q，再付至多 $\rho_d$。不需要下界控制各条件密度。

给定 $(z,U)$，可用独立布朗桥重建 u，桥的条件律不读 X,V。RT1 的最佳平方逼近可以与随机候选 $\sqrt{dq(V|u)/d\nu_z(V)}$ 比。给定 $X,z,u$ 后 V 的律只读 X。积分后误差为 $E_{X,u}H^2(p(V|X),q(V|u))$。由[平方 Hellinger 与绝对差](https://arxiv.org/abs/1206.2459)，
$$
 \boxed{\mathcal E_V\le 2\rho_d.} \tag{RT4}
$$
这里没有假定条件 Hellinger 距离随信息单调。对固定比例 $s_0<2d$ 且 $2d-s_0\gtrsim h$，若 $Z_{s_0}=O(1)$，用 $\sup_{x\ge0}xe^{-(2d-s_0)x}\le1/(e(2d-s_0))$ 逐谱项求和，$\rho_d=O(h^{-1/2})$。另需 $\ell\ge s_0$ 以支付 RT3 的 H。RT4 本身只用同一空间盒上的相邻时间迹。

## RT5 · 两步合看，检验到达时间边界的方向

[OpenAI 真空坍缩 V 的双步证明](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-V-Stable-attractors-and-curvature-growth-in-vacuum-collapse-December-30-2026/build/main.tex#L18919-L18940)在第二次作用中代回第一次的输出，保留联合算子再估范数。这里对应的联合量如下。它的证明只用条件期望和正谱，没有移用原稿的几何假设、波包估计或指数。

写 $B_z g(V)=E[g(X)|z,V]$。则
$$
 \mathcal T_k(t)=E_z\|B_zK_z^k f_z\|_{L^2(V|z;\mathbb R^{4m})}^2=M_{V,k}(t),\qquad
 \boxed{\sqrt{M_W(t)}\le\epsilon_W+\sqrt{\mathcal T_k(t)}.} \tag{RT5}
$$
给定 z,V 后 X 与 W 独立，故 $M_{W,k}\le\mathcal T_k$。RT2 先用于 W，**无需 RT4 的额外时间余量**。若还要知道这一检验是否忠实反映更强的 V 目标，RT2 和 RT4 进一步给 $|\sqrt{M_V}-\sqrt{\mathcal T_k}|\le\epsilon_V$。V 条件较强，未给出它对 W 的反向比较。

在给定同一 $(z,V)$ 后独立抽两个 $X_0,X'_0$，各自运行 k 步，后续只保留 z。记录 $f_z(X_k)\cdot f_z(X'_k)$，其平均恰为 $\mathcal T_k$。若不能得到真实中心，用相同 z、独立 $V,V'$ 的另两条链给出交叉基线，即同 V 时的未中心化点积减去不同 V 时的未中心化点积。两次都要独立抽条件场。该差可能噪声很大。

设 $\Pi_z=\mathbf1_{(1-\lambda,1]}(K_z)$，限在零均值空间，$0<\lambda<1$。沿每个坐标谱分解，
$$
 \left|\sqrt{\mathcal T_k}-
  (E_z\|B_z\Pi_z K_z^k f_z\|^2)^{1/2}\right|
 \le 2\sqrt m\,e^{-\lambda k}.
$$
上式保留 $K_z^k$，不假定 $B_z^*B_z$ 与 $K_z$ 对易。快部用 $E\|f_z\|^2\le4m$。若需充分且不含 k 次迭代的检验，可测
$$
 E_z\big[\|B_z\Pi_z\|_{\rm op}^2 \|\Pi_z f_z\|_{L^2(\pi_z)}^2\big].
$$
也可对互不相交的慢谱窗分别乘各窗的谱上端 k 次幂，再按二范数三角相加。分开取全空间的两个算子范数会丢失方向。即使各算子都保留某些信号，也可能在合成后几乎消掉。

## RT6 · 物理窗口与直接反查

取 $m=3(4h)^3,\ \beta=O(\log h)$，$\beta$ 有正下界，$\Delta=O(h^{-1}), H_r=O(1)$，r 固定。取 $u=A\log h$，A 足够大。对每个 t 同取 $k=\lceil h^\alpha\rceil$，$0<\alpha<1/2$，$\lambda=4\log h/k$（充分大 h）。由 RT1–3，
$$
 \sup_{[c\beta,\beta]}\sqrt\beta\,\epsilon_W
 =O(h^{\alpha-1/2}\log h)+o(1),\qquad
 2\sqrt{\beta m}\,e^{-\lambda k}=o(1).
$$
所以只剩谱值在 $1-4\log h/k$ 以上的链方向经真实 V 读出后的合计二阶矩，目标 $O(1/\beta)$。这给出**双向逼近 W 的慢部**，其中 W 自身作最后读出。改以 V 读出是单向充分检验。若同时满足 RT4 和 RT3 的 V 条件，取 $\alpha<1/4$ 即得 V 版本双向逼近。同裸参数立方差如何给出早迹，见 [SC4](../etd60-wilson-cubes-20270102/SCORE.md)，此处并未证明该差有界。联合谱窗若空，或输出范数足够小，上述目标成立。一般情形仍待证。

只用端点信息不能肯定慢项小。令隐变量为均匀符号，Y 的 m 个标量全等于该符号，D 就是符号，当前信息为空，补读强度为一。以合计读数定符号，误率至多 $e^{-m/2}$，故剩余条件熵趋零，但 $M_D=m$。此例的当前读数不是正强度 Wilson 读数，专门反查从端点和抽象核直接删去慢项的推论。[return.py](return.py) 另核验不对易的有限模型、真正的连续高斯补读、边界桥和慢谱测试。
