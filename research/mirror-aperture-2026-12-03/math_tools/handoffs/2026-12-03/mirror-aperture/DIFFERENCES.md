# 时间差可以随时距增阶，临界阶为根号时间

采用 [ROTATED](ROTATED.md) 的真实物理旋转源及原有极限顺序。若每个正臂对同一列施加 d 次时间差，固定物理步长 \(h>0\)，则能量权为
\(w(E)=(1-e^{-hE})^{2d}\)。在本节 d 是差分阶数，T 是两源中心间的总时距。每个 q 先固定 d，原热圆上逐臂求和，保留交叉，按同一次差分后的反射总量归一。时间差移动整簇，角度、位置和标签不另选。

**结论。** 允许 \(d=d_q=o(\sqrt T)\)。在 \(T/q=O(1)\) 的原旋转提取下，
\[
 \chi_q(s)=\frac{\sum_{l=0}^{2d}(-1)^l{2d\choose l} C_q(T+lh,s\sqrt T)}
                  {\sum_{l=0}^{2d}(-1)^l{2d\choose l} D_q(T+lh)}
        \ \longrightarrow\ \exp(-\Delta s^2/2)                        \tag{14}
\]
对有界 s 一致。时间平移固定 h₀ 后的分母比另趋 \(e^{-h_0\Delta}\)。因而若新带宽 \(s\sqrt T\) 的原镜像行 (8) 给正下端 \(\eta\)，则
\[
                  \boxed{\ \Delta\ge-\log(1-\eta^2)/s^2\ }.           \tag{15}
\]
这里**无需**独立支付 I，也无需给 \(\Gamma\) 常数上端。带标签正权合计始终使用同一个时间滤子。原有限格统计误差仍须相对差分后的总量控制。任一具体镜像行的 Wilson 晚时正下端尚未获得。

## 1　从有限旋转到局部微分关系

沿 [ROTATED 第 2 节](ROTATED.md) 记 \(f(u,z)=C_q(u,uz)-D_q(u\sqrt{1+z^2})\)。同样的零点在每个 u 同时成立。对 \(|u'-u|\le1\) 的复 u' 也成立，由实开区间恒等和解析性即可。上端估计只需将 \(u-2b\) 换为 \(u-2b-2\)，将 \(ur\) 换为 \((u+1)r\)，增加 \(O_{\Delta,r}(1)\) 的指数费用。第二项用 \(|\sqrt{1+z^2}|<2\)。取固定更小的 r 与低窗参数，仍保留指数裕量。

对 \(|z|\le r/8\)，各圆盘因子至多
\((1/8+1/2)/(1-1/16)=2/3\)。m 个正负零点对提供 \((2/3)^{2m}\) 的上端。令 r 足够小使线性于 r 的零点收益压倒 \(O(\Delta BT r^2)\)，再固定低窗宽度。Cauchy 导数界在 \(|z|\le r/16\) 给
\[
 |f_z|+|f_u|\le C e^{-c q} D_q(u).
\]
注意 \(f_u\) 固定 z 求导。径向项在以下组合里完全抵消，所以对 \(u\in[T,BT]\)、\(|x|\le s_0\sqrt T\) 有
\[
 |u\,\partial_x C_q(u,x)-x\,\partial_u C_q(u,x)|
 =|(1+z^2)f_z-u z f_u|\le C e^{-c' q}D_q(u),\qquad z=x/u .           \tag{16}
\]
多项式因子已缩入正指数。若只取 \(T=o(q)\)，粗界足以证明 (16)，只用正能锥即可。

## 2　先乘回每一项的真实时距

更一般地设 \(w(E)=\sum_l a_l e^{-\delta_l E}\ge0\)，\(0\le\delta_l\le(B-1)T\)，由同一时间表半正定 W 产生。记
\(D_w=\int we^{-(T-2b)E}d\mu_q\)，
\(\Gamma=\sum|a_l|D_q(T+\delta_l)/D_w\)。
允许把相同时间项先合并，但统计上必须保留同一平均定义。假设
\[
 \log\Gamma=o(T),\qquad E|w'(E)|\le A_q w(E),\qquad A_q=o(\sqrt T)
                                                                    \tag{17}
\]
在实际正能支撑成立。概率期望 \(E_w\) 用 w 倾斜。原低窗尾比较给
\(E_w|E-\Delta|\to0\)。把 (16) 对各 l 乘 \(a_l\) 后相加。将 \(u=T+\delta_l\) 中的额外项移到另一侧，因 \(\sum_l\delta_l a_l e^{-\delta_l E}=-w'(E)\)，获得
\[
 \chi_q'(s)=-s E_w[E\cos(s\sqrt T p)]
    -\frac{1}{\sqrt T\,D_w}
       \int w'(E)p\sin(s\sqrt T p)e^{-(T-2b)E}d\mu_q
    + O(\Gamma e^{-c'q}/\sqrt T).
\]
导数项由 \(|p|\le E\) 及 (17) 控制在 \(A_q/\sqrt T\) 内。由 \(\chi_q(0)=1\) 和常数变易公式，解 \(\chi_q'+s\Delta\chi_q=o(1)\) 即得 (14)。先把 u 换成 T 再取符号和会丢失这一项。

对上文的 d 次差，\(Ew'/w=2dhE/(e^{hE}-1)\le2d\)。每个 \(\epsilon>0\) 取有正质量的固定正窗 \([l,r]\subset(0,\Delta+\epsilon)\)，\(l>0\)。分子至多 \(4^d e^{-(T-2b)\Delta}\)，分母至少
\(c_\epsilon(1-e^{-hl})^{2d}e^{-(T-2b)(\Delta+\epsilon)}\)。
故只要 \(d=o(T)\) 已有 \(\log\Gamma=o(T)\)。步长可不同，只要有共同正下端且总步长受上述 BT 约束。对固定阶差，由 (9) 也有
\(T E_w p^2=E_w E+E_w[p^2 w'/w]+o(1)\to\Delta\)，
因为 \(p^2/E\le2(E-\Delta)\)。这给固定物理宽度的相应二阶检查。任意 \(d=o(\sqrt T)\) 时不从 (14) 直接交换二阶导数。

## 3　临界反例保留真实垂差

取四维无质量自由标量，源 \((U_{e_y}-I)\varphi\) 置于旋转中心，位移沿 x。任意 q 的平面旋转都保持该源。在正时距的两点函数下，能量 \(E=|\mathbf p|\)，方向 \(\omega\) 均匀，未归一谱为
\[
          E\,2(1-\cos(E\omega_y))\,dE\,d\omega .
\]
忽略无关正因子。故 \(D(T)\propto T^{-2}-(T^2+1)^{-1}\)，\(\Delta=0\)，角恒等精确。设 \(d/\sqrt T\to c>0\)。同一时间差处理后
\[
 \sqrt T E\ \longrightarrow 2c,\qquad
 \chi_q(s)\longrightarrow
       3\,\frac{\sin z-z\cos z}{z^3},\quad z=2cs,\qquad
             T E_w p_x^2\longrightarrow4c^2/5.                      \tag{18}
\]
在零点取连续值。证明用
\((1-e^{-hE})^{2d}=E^{2d}\int_{[0,h]^{2d}}\exp[-E\sum v_i]\,dv\)。
先将垂差乘子换成 \(E^2\omega_y^2\)，得到 Gamma 分布的正混合，形状 \(2d+4\)，率在 \([T,T+2dh]\)。均值、方差、四阶矩直接给 \(\sqrt T E\) 的二阶收敛和一致四阶矩界。真乘子与替代乘子之比在 \([0,1]\) 且趋一，故结论保留。方向密度按 \(\omega_y^2\) 倾斜，x 坐标的密度为 \(3(1-z^2)/4\)，其特征函数给 (18)。

还可直接检验**原旋转 Gram 的误报**。取 \(s=c=h=1\)，极限约 .65309666，严格小于一。若遗漏 (17) 的阶数限制，以 \(-2\log(\chi_q(1))\) 读质量会报正值。原时间延迟比却仍趋一。这个反例否定的是未校准的位移读谱，没有断言某个指定的带内试词已通过。它也没有实现整个 Wilson 稠密词库。[contrast.py](contrast.py) 直接在 \(T=65536,h=1,d=256\) 用有理数交乘，空间与时间比分别为 .650554235905、.992187796027，绝对值计费的十进对数约 1447.14。

## 4　临界阶也可以校准

设 \(\limsup d/\sqrt T=c<\infty\)，仍取原时间差。置 \(z_q^2=T E_w p^2\)。由 (9) 乘各项真实 u，\(p^2/E\le |p|\) 给
\[
       z_q^2=E_w E+E_w[p^2 w'/w]+o(1)
           \le\Delta+2(d/\sqrt T)z_q+o(1).
\]
因此若 \(\Delta=0\)，有 \(\limsup z_q\le2c\)。对任意 \(s>0\)，函数 \(y\mapsto \cos(\min\{s\sqrt y,\pi\})\) 单调不增且凸。弧内二阶导数的符号是 \(\sin r-r\cos r\ge0\)，接常值处导数为零。故 \(\liminf\chi_q(s)\ge\cos(\min\{2cs,\pi\})\) 在无隙假设下成立。

若 \(\Delta>0\)，则 \(E_w[p^2 w'/w]\le (2d/(T\Delta))z_q^2\)，于是 \(z_q^2\to\Delta\)。微分式中的额外项至多
\(2d E_w|p|/(\sqrt T\Delta)\le 2d z_q/(T\Delta)\to0\)。因此有隙时仍得 (14)。这一半论证甚至允许 \(d=o(T)\)，保持总时距及 \(\log\Gamma\) 假设。

合并两向，只要 \(2cs<\pi/2\) 且 (8) 付出 \(\eta>\sin(2cs)\)，就排除 \(\Delta=0\)，随后按有隙分支得到原强度的 (15)。固定物理带宽 R 时同理，\(\gamma>2c\) 即得 \(\Delta\ge\gamma^2\)。阈值只作充分条件，不声称最优。这里的计算顺序避免了先假定有隙再使用有隙位移律的循环。
