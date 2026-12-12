# 起始盒必须多大，中心通量贡献了多少熵

下列推论以链接中的项目研究稿为前提。未在此重证弱耦合展开、谱极限或十月构造。圆长和边长未乘 $a$ 时均为格步，$\beta$ 为 Wilson 裸参数。

## 1　排除一段起始尺度

固定紧连通群，李代数非阿贝尔简单，固定忠实酉表示。四维普通各向同性 Wilson，完整站点 Gauss 投影和全部中心扇区。令 $L\ge4$ 为偶数，空间立方边长 $L$，短圆 $n=L/2$，写
$$
 u_L=Z(L;L,L,L)/Z(L/2;L,L,L)^2,\qquad S_2(n)=-\log u_L .
$$
原始转移和除以同一真空首值的转移给同一纯度。$L,\beta$ 同时趋于无穷时，[第 70 轮 BULK (23)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/4fc45cda44ad995cba1d37cb4b4693631cf8546f/research/spatial-low70-2026-12-12/math_tools/handoffs/2026-12-12/spatial-low70/BULK.md) 蕴含
$$
 S_2(L/2)=H_\beta+C_G+2\Phi(1/2,1,1,1)-\Phi(1,1,1,1)+o(1+L^4/\beta^2). \tag{1}
$$
沿用[原记号](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/4fc45cda44ad995cba1d37cb4b4693631cf8546f/research/spatial-low70-2026-12-12/math_tools/handoffs/2026-12-12/spatial-low70/README.md)，$H_\beta=(d/2+\dim Z(\mathfrak g))\log\beta+u_G\log\log\beta$，$d=\dim G$，$u_G$ 数 $\mathfrak{su}(2)$ 简单理想，$\Phi$ 为零次齐次形状函数。

**证明。** 取 $m=\lfloor\min(L/2,\sqrt\beta)\rfloor$。两个几何的最短边均至少 $m$，且 $m\to\infty$。两倍短圆的对数配分减长圆时，体积项完全抵消，截距留下整整一份。两处误差各为 $o(L^4/m^4)$。每面权乘固定常数同样抵消。

若 $L=O(\sqrt\beta\,(\log\beta)^{1/4})$ 且 $L\to\infty$，余项为 $o(\log\beta)$，故
$$
 u_L=\beta^{-d/2-\dim Z(\mathfrak g)+o(1)}\longrightarrow0.
$$
特别地，基本 $SU(2)$、$1\ll L=O(\sqrt\beta)$ 时 $u_L\sim c_G\beta^{-3/2}/\log\beta$，其中 $c_G=\exp[-C_G-2\Phi(1/2,1,1,1)+\Phi(1,1,1,1)]$。

有界 $L$ 另证。按[第 71 轮 SPECTRUM (19)–(27)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b3de947ae6129476862cee7b9d63b64a9a232535/research/spatial-well71-2026-12-12/math_tools/handoffs/2026-12-12/spatial-well71/SPECTRUM.md)，任意固定数目的中性前列本征值与真空之比均趋一，故固定 $n$ 的真空归一热迹趋于无穷。由 $u_L\le1/Z_n^{\rm norm}$ 得 $u_L\to0$。只有有限个整数盒要处理。

**必要条件。** 若 $\beta\to\infty$ 且 $\inf u_{L_0}>0$，则
$$
 \boxed{\displaystyle L_0/[\sqrt\beta\,(\log\beta)^{1/4}]\longrightarrow\infty.}\tag{2}
$$
否则取比值有界子列，再取有界或趋于无穷的边长子列即可。这排除了[第 64 轮纯度起点](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/92a063006a655cfbe2ac96a8b706c3cb84593304/research/spatial-record64-2026-12-12/math_tools/handoffs/2026-12-12/spatial-record64/UNIFORM.md)的一段选择，也排除了该段内能保证纯度有共同正下端的真实前缀费用。由[原式 (18)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/92a063006a655cfbe2ac96a8b706c3cb84593304/research/spatial-record64-2026-12-12/math_tools/handoffs/2026-12-12/spatial-record64/PREFIX.md)，$C_{\rm pre}\ge1-\sqrt{u_L}$。[换接式 (5)](SWITCH.md) 的完整成功率在这一段也必须趋零。

超过 (2) 仍需正证，不能猜测大盒余项的符号。这没否定 $\beta=2.299188$ 的单独 $12^3\times6$，也没否定固定物理长度的起点。沿对数裸轨迹 $a\sqrt\beta(\log\beta)^{1/4}\to0$。若改取其它固定正有理比例 $n/L$，只需相应替换 (1) 的形状差。

## 2　用两个圆长分开中心贡献

令 $\mathcal Z=Z(G)^3$ 有 $D$ 个元素。用 $Z_\chi(n)$ 表示同一转移在特征 $\chi$ 的热迹，$Z_0(n)$ 为中性，$Z(n)$ 为全迹。定义
$$
 \omega_\chi(n)=Z_\chi(n)/Z(n),\qquad
 p_n(\eta)=\frac{\operatorname{Tr}(U_\eta T^n)}{D Z_0(n)},\qquad
 \Gamma_n=\log\frac{p_{2n}(e)}{\sum_\eta p_n(\eta)^2}.
$$
$e$ 是中心单位元。扭转核非负，故 $p_n$ 是概率且 $1/D\le p_n(e)\le1$，下端用全迹包含中性。全部圆同盒同参。只用中性热迹的碰撞熵记为 $S_{2,0}$，有
$$
 \boxed{\quad S_2(n)-S_{2,0}(n)=\log\frac{D p_n(e)^2}{p_{2n}(e)}
             =-\log\sum_\chi\omega_\chi(n)^2-\Gamma_n .\quad}         \tag{3}
$$
第一式逐长度取比。第二式用有限群 Parseval，$\sum p_n^2=\sum Z_\chi(n)^2/(D Z_0(n)^2)$。因此
$$
 -\log D\le S_2-S_{2,0}\le2\log D.                                \tag{4}
$$
固定群时 (1) 的首项和[第 61 轮的幂指数判据](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/12959a8a2ab786aa3da67be61be92c4e877ad190/research/relative-pressure61-2026-12-12/math_tools/handoffs/2026-12-12/relative-pressure61/PRESSURE.md)均不受此常数项影响。接近一的中性纯度却未必能通过第 64 轮的全迹门槛。

[第 80 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e4417d0bac2803d2f852d60a256624f45bfbffda/research/spatial-joint80-2026-12-12/math_tools/handoffs/2026-12-12/spatial-joint80/JUMPS.md)的首值分布 $\nu_n$ 是对称卷积半群，$\nu_{2n}(e)=\sum\nu_n(\eta)^2$。若 $n,2n$ 的每个真实标号对它均有相对误差 $\le\epsilon<1$，则
$$
 \frac{1-\epsilon}{(1+\epsilon)^2}\le e^{\Gamma_n}\le
 \frac{1+\epsilon}{(1-\epsilon)^2},\qquad
 |\Gamma_n|\le3[-\log(1-\epsilon)].                               \tag{5}
$$
有零权时要求同支撑。[第 82 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/97a55f79b35f57911f2212d576ec619ea0940130/research/spatial-horizon82-2026-12-12/math_tools/handoffs/2026-12-12/spatial-horizon82/README.md)在 $4\le l\le M\le L=\beta^{o(1)}$ 和 $n/\sqrt\beta\ge C_G\sqrt{Ml(1+\log(L/M))}$ 给出的相对误差比每个 $\beta^{-1}$ 的固定正整数次幂都小。因此此时可以把中心贡献近似成 $\omega(n)$ 自身的碰撞熵。两圆实测若违反 (5)，就能否决拟用的误差。只核单位元这一行不足以确认全部稀有标号。

**$SU(2)$ 的时间次序。** 立方空间 $4\le L=\beta^{o(1)}$，$n\sim C L\sqrt\beta$，$C>0$ 固定。令 $\kappa=(\beta L^3)^{-1/3}$。在 $n_0=\lceil1/\kappa\rceil$，[第 71 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b3de947ae6129476862cee7b9d63b64a9a232535/research/spatial-well71-2026-12-12/math_tools/handoffs/2026-12-12/spatial-well71/README.md)给出有界的总真空归一热迹。每扇区第二项及以下格能均至少 $c\kappa$。故 $n\ge n_0$ 的尾总权至多 $O(e^{-c\kappa(n-n_0)})$。同时[第 76 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/28a0bb443f3319b2f711e24fbd75a008fb553110/research/spatial-flux76-2026-12-12/math_tools/handoffs/2026-12-12/spatial-flux76/README.md)的七条非中性首格能 $d_\chi$ 满足 $n d_\chi\to0$。这里 $n\kappa\sim C\beta^{1/6}$，两倍时间也成立。故
$$
 Z^{\rm norm}(n)\to8,\quad Z_0^{\rm norm}(n)\to1,\quad
 u(n)\to1/8,\quad u_0(n)\to1 .
$$
相对分辨稀有标号、压掉扇区内激发、全谱真空独占是三种要求。在更晚的 $nd_1\to x>0$ 时才用[第 76 轮 THERMAL (22)–(26)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/28a0bb443f3319b2f711e24fbd75a008fb553110/research/spatial-flux76-2026-12-12/math_tools/handoffs/2026-12-12/spatial-flux76/THERMAL.md)的 $[(1+e^{-2x})/(1+e^{-x})^2]^3$。空间支撑随 $aL$ 缩为零。

## 3　为什么短时间不能只付一次 $\log D$

取 $D=2$，在 $2N$ 个点上交换第一枚二值标签，$N=r^3$，$r\ge2$ 为整数，令 $T=r^{-1}I+(1-r^{-1}){\bf1}{\bf1}^{\mathsf T}/(2N)$。此矩阵逐点严格正、可逆、自伴且正定。中性和奇性两块在时长 $j$ 的迹为 $1+(N-1)r^{-j}$ 与 $Nr^{-j}$。于 $n=2$ 两块几乎等重，$2n=4$ 由中性独占。故 $u/u_0\to1/4$，(4) 上端的因子二不能仅靠正转移消去。[程序](check.mjs) 用整数复核 (3) 和五个参数。此例仅检验一般正转移。

[工具卡](README.md) · [后验夹逼](PROOF.md) · [一次换接](SWITCH.md)
