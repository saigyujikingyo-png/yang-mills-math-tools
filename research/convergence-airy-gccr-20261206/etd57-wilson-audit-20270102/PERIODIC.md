# PE · 任意长宽比的周期极限与时间混合

**PROVED-DRAFT，条件推论。** 固定格距和裸耦合，普通四维各向同性 SU(2) Wilson 周期全迹，概率 Haar。假设某个整数 $j\ge4$ 满足 $A_j\le(23/1000)e^{-\eta}$，$\eta>0$。调用 ETD56 DL3 与 RF1 的有限格结论，以及 [LS2](LIMITS.md) 的 $K_t\le C_t$。未验证物理轨道的起点。

设两只四维周期长方盒 $\Lambda,\Lambda'$ 的所有边均至少为整数 $m\ge4j$。取无限格上同一个有界规范不变局域观测 O，分别按平移嵌入两盒。支撑包含所用键的两个端点，各坐标的最大值与最小值之差至多 $w\le m/4$。允许跨多个时间片及包含时间键。绕环面整周的观测不在此类中。则
$$
 \boxed{\left|\langle O\rangle_\Lambda-\langle O\rangle_{\Lambda'}\right|
 \le 96\,\|O\|_\infty e^{-\eta(m-w)/j}
 \le 96\,\|O\|_\infty e^{-3\eta m/(4j)}.} \tag{PE}
$$
常数取宽，独立于裸耦合、截面维数、观测的键数、最长边及长宽比。

插入核可与 [OpenAI 二维 O(3) 周期极限论证](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-canonical-massive-continuum-limit-of-the-two-dimensional-O3-model-October-4-2026/build/sections/trace.tex#L262-L395) 对读。本篇另处理时间键、冻结的短边及无限格反射内积。

## PE1 · 插入跨片观测

任选一轴为时间，固定其余三边 L，写 $V=\prod_i L_i$。用空间键的 Haar $L^2$ 实现一步传递 T。每层空间面权均分给相邻两步，步内积分连接两层的时间键及时间面权，保留完整 Gauss 平均。因此 T 有逐点非负实核。另用正传递的谱非负性。记 $P=T/\lambda_0$，$F_L(v)=\log\operatorname{Tr}P^v$，在 $\min L_i\ge2j$ 时 RF1 给唯一首根及
$$
 \Pi=|\Omega\rangle\langle\Omega|,\qquad
 \|P^s-\Pi\|\le e^{-\eta s/j}\quad(s\ge1).
$$
也可在完整切片空间保留投影外的零根。

沿本轴取支撑区间 $[0,a]$，$a\le w$，把周期接缝放在区间外。若 $a\ge1$，在 a 步核的路径积分中乘入 O，再积分内部切片和全部 a 层时间键，除以 $\lambda_0^a$，得 $D_O$。端点空间键是核变量。即使 O 含时间键，也在积分这些键**之前**乘入。记 $M=\|O\|_\infty$，逐点有
$$
 |D_O(x,y)|\le M P^a(x,y),\qquad
 |D_O f|\le M P^a|f|,\qquad \|D_O\|\le M.
$$
有限格的连续 Wilson 核平方可积，故 $\|D_O\|_{\rm HS}\le M\|P^a\|_{\rm HS}$。实际估计只用算子范数。$a=0$ 时用乘法算子，仍有相同范数界。用 u 记本轴的周期步数。切开再接回给
$$
 \langle O\rangle_{u,L}=\frac{\operatorname{Tr}(D_OP^{u-a})}{\operatorname{Tr}P^u}.
$$
余段长度至少两步时迹类性直接由两个 Hilbert–Schmidt 核保证。分子首根项为 $v_L=\langle\Omega,D_O\Omega\rangle$，其余项绝对值至多 $M(e^{F_L(u-a)}-1)$。分母减一至多 $e^{F_L(u-a)}-1$。对任意 $2\le t\le u-a$，结合平凡界 $2M$ 得
$$
 |\langle O\rangle_{u,L}-v_L|
 \le 2M\min(1,e^{F_L(t)}-1)\le4M F_L(t). \tag{1}
$$
同一截面上改时间长度不改变 $v_L$。不同截面间无需辨认真空向量。

## PE2 · 从最长边开始逐档缩短

若 $\min L_i\ge t$，固定截面的首根增长率不小于无限压力，逐轴单调给
$$
 F_L(t)=tV[\pi(t,L)-\lim_{u\to\infty}\pi(u,L)]
 \le(tV)[\pi(t^4)-\pi_\infty]\le(V/t^3)C_t.
$$
这条式子适合相近的边长。逐档封顶时，未动的短边可能小于 t，不能直接沿用它。为此保留 RF1 冻结空间边的步骤。

令 $q=2^d j$，$2j\le L_i\le4q$。写 $x_i=\min(L_i,2q)$，$B(q;L)=2F_L(q)-F_L(2q)$。RF1 给 $B(q;x)\le b e^{-\eta q/j}$，$b=23/1000$。把 $L_i>2q$ 的 k 根边在 x 上改为 $4q$ 得 z。按 DL2 对这 k 根边依次交换轴，
$$
 B(q;L)\le 2qV(z)[\pi(q,x)-\pi(2q,z)]
 \le h_k(B(q;x))\le h_3(b e^{-\eta q/j})\le\tfrac14 e^{-\eta q/j}.
$$
首步用了 $x\le L\le z$ 及 $V(L)\le V(z)$。末步用了 DL3 的 $h_3(b)<1/4$ 和 $h_3(v)/v$ 非减。此处 k 可为零。利用 $F_L(q)\le B(q;L)$，对任意整数 $t\ge q$ 只对激发根升幂，
$$
 F_L(t)\le (e^{F_L(q)}-1)^{t/q}
 \le (\tfrac12 e^{-\eta q/j})^{t/q}
 \le \tfrac12 e^{-\eta t/j}. \tag{2}
$$
这一步保留了实际余段 t 的指数。

取 w 为最大整数投影宽度。令 $t_0=m-w$，$q_0$ 为不超过 $t_0$ 的最大 $2^d j$，$q_i=2^i q_0$，$t_i=q_i$ 对 $i\ge1$。设封顶长度 $r_i=t_i+w$。则 $r_0=m$，$r_{i+1}=2q_i+w\le4q_i$，因为 $w\le t_0/3<2q_0/3$。对每只原盒，从超过最长边的档位倒推，把每条边的上限由 $r_{i+1}$ 改成 $r_i$，逐轴只改超长边。每次所改轴的两个长度均至少 $r_i$，其余边均在 $[m,4q_i]$，可用 (1)–(2) 取 $t=t_i$。单次代价至多 $4M e^{-\eta t_i/j}$。两盒最终均到 $m^4$，每档合计至多八次。

令 $x=\eta(m-w)/j$。若 $x\ge\log2$，因 $t_i\ge2^{i-1}t_0$ 对 $i\ge1$ 成立，
$$
 \sum_{i\ge0} e^{-\eta t_i/j}\le e^{-x}+\sum_{i\ge1}e^{-2^{i-1}x}
 \le e^{-x}+\frac{e^{-x}}{1-e^{-x}}\le3e^{-x}.
$$
若 $x<\log2$，平凡界 $2M$ 已足够。由此得 PE。

## PE3 · 周期极限的存在和混合

固定格距，最短边趋于无穷。PE 对每组固定有限键上所有范数至多一的规范不变函数一致。任意局域有界 Borel 函数可先在所用键的端点对规范变换作 Haar 平均，既不增范数也不改变周期期望。因此每个有限边集的边缘律在全变差下 Cauchy。极限边缘相容，给出平移不变的无限格概率律 $\omega$，与长宽比路径无关。此处只断言周期边界选出的极限。

沿任一轴，两个有界局域观测 $O_1,O_2$ 的支撑带有序，前一带末片至后一带首片相距 $s\ge1$ 个格步。先固定足够大的空间 L，令时间周期趋于无穷。将两带分别写成 PE1 的插入，余下闭合段趋于首根投影。减去均值乘积后得到
$$
 \langle\Omega,D_1(P^s-\Pi)D_2\Omega\rangle .
$$
其绝对值至多 $\|O_1\|_\infty\|O_2\|_\infty e^{-\eta s/j}$。再放大空间三边，PE 的误差界对足够长的时间周期一致，故此迭代极限就是上述 $\omega$。于是
$$
 |\omega(O_1O_2)-\omega(O_1)\omega(O_2)|
 \le\|O_1\|_\infty\|O_2\|_\infty e^{-\eta s/j}.
$$
还能将两个上确界范数同时改成标准差。因 P 保正，可选 $\Omega\ge0$，例如对一份首根向量取绝对值仍使 Rayleigh 商达到 1。对固定起片 x 的正路径权乘末片 $\Omega$，用 Cauchy 得
$$
 |D_O\Omega(x)|^2\le(P^a\Omega)(x)(D_{|O|^2}\Omega)(x)
 =\Omega(x)(D_{|O|^2}\Omega)(x).
$$
积分即 $\|D_O\Omega\|^2\le v_L(|O|^2)$，反向积分对 $D_O^*\Omega$ 同样成立。对两个观测分别减去各自的 $v_L$，再取空间极限，得到
$$
 |\omega(O_1O_2)-\omega(O_1)\omega(O_2)|
 \le e^{-\eta s/j}\prod_{i=1}^2\left(\omega(|O_i|^2)-|\omega(O_i)|^2\right)^{1/2}.
$$
有界柱函数在各自支撑带的 $L^2(\omega)$ 中稠密，故也适用于两侧相隔 s 步的半空间中各自平方可积的函数，跨越分隔区的键不属于任何一侧。未比较其他边界条件选出的态。

若同一裸轨道有 $j_N/n\to R_0>0$ 和共同严格余量 $\eta$，这些界在物理长度上保持一致。若 $s/n\to\tau>0$，混合因子趋于 $e^{-\eta\tau/R_0}$。对范数一致有界、期望及乘积期望有共同极限的观测可以传递该界。若固定物理周期的局域期望沿同一子列收敛，则 PE 还允许以最短物理边趋于无穷的周期盒一致逼近各截止的无限格期望。没有证明固定物理盒本身收敛、重整化无界场的控制、连续极限非平凡性或真空表示的稠密覆盖。

## PE4 · 反射内积下的推论

令 $\Theta$ 取过零片的时间反射并复共轭，反向键取群逆。对正时间半格的有界局域 F，把零片至支撑首片间的空段也计入 $D_F$。在有限空间、无限时间的真空期望 $v_L$ 下，反向路径给伴随核，零片两侧各付半份空间面权。故对正时间半格的 F、G 及整数 $s\ge0$，
$$
 v_L((\Theta F)\tau_s G)
 =\langle D_F\Omega,P^sD_G\Omega\rangle .
$$
$s=0$ 时两段可共用零片的空间键，合并时只积分一次。由此在无限格周期极限得到半正定反射内积 $(F,G)_+=\omega((\Theta F)G)$。记 $F_c=F-\omega(F)$，取有限空间相应中心化后放大空间，得
$$
 |(F_c,\tau_s G_c)_+|\le e^{-\eta s/j}\|F_c\|_+\|G_c\|_+ .
$$
同一恒等式还给平移对称性 $(F,\tau_1G)_+=(\tau_1F,G)_+$ 和 $(F,\tau_1 F)_+\ge0$。故在反射零空间取商并完备化后，正时间一步平移是正自伴收缩，常数正交补上范数至多 $e^{-\eta/j}$。这是该格距周期态生成空间的谱界。

若沿加细子列有反射内积和所有固定正物理时间的平移矩阵元收敛，且极限向量在指定连续真空表示中稠密、平移为强连续半群 $e^{-\tau H}$，则同一不等式可直接传递，常数正交补上 $H\ge\eta/R_0$。这些前提及正交补的非平凡性仍须独立证明。
