# 把快度相位的检验换成一次真实空间平移

沿用 [PHASE](../boost-prefix/PHASE.md) 的同一平面零角源、正能非空、逐相去真空和固定物理布局的分离矩匹配。写 $E=M\cosh u,\ p_x=M\sinh u,\ M>0$。$D(T)=\int e^{-TE}d\nu(M)du$，$m$ 是正谱底。每次先固定 T 及本次所需布局，细化、扩盒并完成相应涂抹极限，最后 T 无界。半盒在原时间 0 与对跖两墙上取 x 闭负半侧，两端一起向正侧移 $s\sqrt T$。$s\ge0,\delta>0$。

## 一　不用高次实布局表的一条充分检验

固定 $K>0$，例如 $K=\log16$。在同一原源上找任一 $h_T>0$ 使
\[
           D(T+h_T)\le e^{-K}D(T).                                 \tag{13}
\]
然后只在 x 方向把源整体平移到
\[
                 x_T=b_T\sqrt T,\qquad b_T=\delta h_T/K .           \tag{14}
\]
不移动 t 中心 $T/2$，不换插入系数。平移前后全部纯时间矩相同。若移动半盒内有可测 g 使
\[
 2\operatorname{Re} E[\bar g O_{x_T}]-\|g\|^2\ \ge\ (p-o(1))D(T),
                     \qquad 1>p>e^{-K},                            \tag{15}
\]
沿无界时距成立，则 $m>0$，且
\[
               p\le\Phi(2(sm-\delta)/\sqrt m).                     \tag{16}
\]
故 [PHASE (6)](../boost-prefix/PHASE.md) 的 m 下端原样成立。$s=\delta=1$，$p=1/8$ 给 $m>1/2$，若另有应力到相的 Ward 接口则 $\Delta_\xi>1/4$。归一化中不扣掉不可见部分。没有这样的四维长时观测附在本卡。

(13) 对每个 T 都能做到，因为无零原子，h 可任意大。它本身没有给正隙。对 $l\ge1$ 阶横向应力，由 [REAL §2](../boost-prefix/REAL.md) 可在 $h=T(e^{K/(2l+2)}-1)$ 以前找到越线点。实际宜由固定小正步起倍增，选择首个有证据的 h。直接选最迟的线性 h 往往让 (15) 失效。允许从不同 h 中选，但必须对 (13)、(15) 同时计入选择代价。实际可取 $b_T\ge\delta h_T/K$ 以向远侧舍入。$K=\log16$ 时用 $b_T=4\delta h_T/11$ 即够，因 $\log16>11/4$。

## 二　不让无隙分支利用增长的布局

移回旧半盒，记 $r=(b_T-s)\sqrt T$。当 $r\ge0$，有一个有限 T 的物理上界
\[
       \|P_A F_r\|^2\le D(\sqrt{T^2+4r^2}).                        \tag{17}
\]
这里左边按原格极限聚点解释。证明采用 [PROJECT (3)](../boost-prefix/PROJECT.md) 的比较投影，只用其**上端**。对每对频率 $\omega,-\omega$，任意 $0\le\theta\le\pi/2$ 都有
\[
 \frac{|e^{-\pi\omega}f_++\epsilon f_-|^2}{1+e^{-2\pi\omega}}
     \le e^{-2\theta\omega}|f_+|^2+e^{2\theta\omega}|f_-|^2 .
\]
因为 $(1-e^{-2\theta\omega})(1-e^{-2(\pi-\theta)\omega})\ge0$。积分并把原波 $e^{-TE/2+ir p_x}$ 移到 $u+i\theta$，平方范数为 $D(T\cos\theta+2r\sin\theta)$。逐个 M 的移线由正缓冲允许，最优角 $\tan\theta=2r/T$。这里只用一个实际位移的原源；移线用于证明上界。

由于 $p>e^{-K}$，(13)、(15)、(17) 强制
\[
 4(\delta h_T/K-s)_+^2 < 2h_T+h_T^2/T                              \tag{18}
\]
最终成立。否则可见平方连 (13) 都超过不了。这个式子直接排除 $h_T\to\infty$ 的任何子列，同时用实际 $b_T$ 代换也得 $b_T$ 有界。从有界子列取 $h_T\to h,\ b_T\to b$。倾斜能量趋于 m，故 $D(T+h_T)/D(T)\to e^{-mh}$，必有 $mh\ge K$。于是 $m>0,\ bm\ge\delta$。未假设阈值有原子或连续谱密度。数值未落在严格侧时不能作此结论。

对有限极限 b，原波只多了实平移相位。$\omega/\sqrt T$ 的特征函数为
\[
 E_T\exp[-T(\cosh v-1)E+2ir\sinh(v)E],\qquad v=t/(2\sqrt T).
\]
故极限是均值 $(b-s)m$、方差 $m/4$ 的正态分布。比较投影在正高频趋零，负高频至多一，得 (16)。若希望省掉正态极限，仅 (18) 已给 $m\ge K/h_*$，$h_*$ 是 $4(\delta h/K-s)_+^2=2h$ 的唯一正大根。

## 三　只用一次平移来逼近半侧配对

若希望不用预设 p，取 $K_T\to\infty$，选 (13) 等号的 $h_T$ 或按固定步长向上取整，使用精确斜率 $\delta/K_T$。$m>0$ 时由 $\mathbb E_T E\to m$ 以及
$m\le-\partial_T\log D(T)\le \mathbb E_T E$，有 $h_T/K_T\to1/m$。原相位与单平移的相对波函数误差趋零。确实 $\sqrt T p_x$ 的二阶矩为 $\mathbb E_T E$，来自分部积分，且 $u/p_x\to1/m$ 依概率成立，使用有界的相位差即可。

若 $m=0$，则 $h_T/K_T\to\infty$。此时不宣称两种波在全空间相近。令 $a_T=\sqrt{T^2+4r^2}-T$，$G_T(a)=-\log(D(T+a)/D(T))$ 递增凹，故
\[
 G_T(a_T)\ge\min(K_T,K_T a_T/h_T)\longrightarrow\infty .
\]
最后一步由有理化见 $K_T a_T/h_T$ 至少为常数乘 $\min(h_T/K_T,\sqrt T)$。由 (17) 真实平移波在半侧的投影趋零。原快度相位的半侧投影由 [PHASE (4)](../boost-prefix/PHASE.md) 也趋零。故两者对**同一半侧**的任意有界归一试词配对之差趋零。切勿把它换成全空间相对误差结论。若每个 T 的有限表只近似原相位，还要先按 [REAL](../boost-prefix/REAL.md) 的次序把相对误差压到零。

本页以另外一项同源时间比较换掉了增长的多项式布局。对有隙但半侧失明的模型，单平移不自动产生预测。原格生产点的主要难处仍是 (15) 的真实信号。
