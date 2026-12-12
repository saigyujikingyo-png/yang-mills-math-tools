# 全原边记录在微盒临界区间的极限统计量

本页给 [DETECT (23)](DETECT.md) 的完整极限，允许报告的物理带宽为正常数，甚至允许给出全周期记录及离开局部大盒的原边。给预测者的微盒一侧仍只有规范轨道。

## 1　结论

\(G\) 同时为群的记号及前文标量核的记号，本页把后者写成 \(G_0\)。令 \(g=\dim G,\ \lambda=t/\beta\)。在 [FIBER](FIBER.md) 的 \(d=1\) 情形，每条报告都是单根原边，恰好观测一次。报告集至少覆盖 \(B_w\) 的全部原边，盒外可选任意其它原边。令
\[
        w\to\infty,\qquad w^6\ell^{C_1}/\beta\to0,\qquad
                   \lambda w^4\to b\in(0,\infty).
\]
取 \(C_1\) 足够大。第 64 轮 (H13) 的 \(w\sim b^{1/4}(\sqrt\beta/\ell)^{1/4}\) 满足这些条件。令 \(V\) 包含上述报告，可再给 [FIBER](FIBER.md) 的外场 \(\omega\) 或其任意函数。用 \(P=\mathcal L(O_w,V)\)，\(Q=\mathcal L(O_w)\otimes\mathcal L(V)\)。定义
\[
    \kappa=3 b\,G_0(0),\qquad
    \Lambda_\kappa(Z)=\int_G
      \exp\{\sqrt\kappa\,\langle Z,\operatorname{Ad}_u\rangle_{\rm HS}
                                               -\kappa g/2\}\,du .
\]
\(Z\) 为 \(g\times g\) 独立标准实高斯表，\(du\) 为概率 Haar，伴随作用用原内积正交基。则
\[
 \boxed{\displaystyle
 \lim\|P-Q\|_{\rm TV}= E(1-\Lambda_\kappa(Z))_+,\qquad
 \lim I(O_w;V)= E\Lambda_\kappa(Z)\log\Lambda_\kappa(Z).}            \tag{36}
\]
这两个极限是在固定物理圆上随原格细化取得。最少报告和最多报告给相同的极限。统计量的参考试验是在一个 \(g\times g\) 实高斯表上检验零均值与一个共同随机伴随旋转的均值 \(\sqrt\kappa\,\operatorname{Ad}_u\)。

## 2　闭流白化矩阵的每色迹

沿用 (12)–(14) 的白化，选择 \(F=F_0\otimes I_g,\ H=H_0\otimes I_g\)，方向表在原大盒内，按零延拓。以下范数与迹先不计颜色。则
\[
         \operatorname{tr}(H_0^*H_0)=3G_0(0)w^4+o(w^4),
                       \qquad \|H_0\|=o(w^2).                      \tag{37}
\]
证明先把 \(\mathrm d^*(\chi G_0 b(j))\) 换成 \(\chi G_0 j\)；由 (15) 的截断环界，差的 Hilbert–Schmidt 范数至多 \(Cw^3/n=o(w^2)\)。在内盒 \(B_w\)，未截断列 \(G_0 F_0\) 的算子范数至多 \(Cw\)。确实，限制到 \(B_w\) 的核 \(G_{0,B}\) 行和至多 \(Cw^2\)，而 \(F_0^*G_{0,B}F_0=I\)。

在全格有限支边表的 \(G_0\) 内积完备化中，所有有限闭流的闭包给出 Fourier 横向投影
\(\mathsf Q(k)=I-D(k)D(k)^*/|D(k)|^2\)，其中 \(D_j(k)=e^{ik_j}-1\)。可直接验证。有限流对偶矩阵系数在每个非零频率上满足 \(D^*j=0\)。反过来
\[
 L_N=\mathrm d^*\frac1{16}\sum_{r=0}^{N-1}
             (I-\Delta/16)^r \mathrm d,\qquad
 \widehat L_N(k)= f_N(k)\mathsf Q(k),\quad
 f_N(k)=1-(1-|D(k)|^2/16)^N                                       \tag{38}
\]
作用在任意单位边上给有限闭流，在 \(G_0\) 内积中由支配收敛趋于该投影。故单根单位边到全格闭流的投影模平方为
\(\int \mathsf Q_{ii}(k)/|D(k)|^2\,dk/(2\pi)^4=3G_0(0)/4\)。
其到盒内闭流的投影模平方正是 \(\sum_i|(G_0 j_i)(e)|^2\)。对距内盒壁至少 \(N+2\) 的边，以 (38) 给出一致逼近。先固定 \(N\) 取 \(w\to\infty\)，再令 \(N\to\infty\)。盒有 \(4w(w+1)^3\) 条边，故盒内平方和为 (37) 的主项。

盒外至距离 \(O(w)\) 的一层边，按距盒 \(r\ge1\) 分组。在 Bessel 对偶估计 (16) 中，可将 \(G_0(e-\cdot)\) 乘一个距 \(e\) 小于 \(r/2\) 时为零、在盒内为一的截断，过渡差分 \(O(1/r)\)。它的全格一阶差分平方和至多 \(C/r^2\)，用 \(U_2,U_3\) 的尾和即可。对无限表可再在无穷远截断，能量误差趋零。故这几层的总平方和至多 \(C w^3\sum_{r\ge1}r^{-2}\)。更远处 (16) 给 \(O(w^2)\)。因此盒外 Hilbert–Schmidt 范数为 \(O(w^{3/2})\)。结合内盒算子上端得 (37)。

## 3　给额外变量的上界

对 [FIBER §5](FIBER.md) 的成功位 \(A_*=1\)，另给
\(C=(\omega,k,B_\perp)\)。本节暂按成功条件律取期望。用没有记录的 (13)、(17) 及 (18)–(19) 的证明，尚未丢弃这些条件变量时已经有
\[
       E D\big(\mathcal L(z\mid C)\Vert\gamma_m\big)=o(1),\quad
       O_w=\Pi_w(z),\quad z=x+u,\quad
                      \sup |u|^2\le C w^6\epsilon^2\ell^{16}=o(1).
                                                                    \tag{39}
\]
先计算原输入，再独立抽取报告。对上界可把所有原边都报一次。给定 \(C\)，将 \(Y/\sqrt t\) 在 \(I_D\) 上左右转到该切片的框架，并减去 \(\sqrt t\exp(\epsilon B_\perp)\)；盒外边减去其已知均值。此变换在给定 \(C\) 时可逆。记结果为 \(Y'\)，则
\[
 D\big(\mathcal L(C,z,Y')\ \big\Vert\
     \mathcal L(C)\,\gamma_m(dz)\,
           N(\sqrt\lambda H z,I)(dY')\big)=o(1).                    \tag{40}
\]
要点是同时上报的远边很多，逐边丢二次余项可能累积。应围绕 \(B_\perp\) 而非零作差。由 Bessel 和截断环估计，
\(\max_e\|H(e,\cdot)\|_{\rm HS}\le C\)。图中 \(\|x\|\le C w^2\ell^3\)，故 \(\epsilon\max_e(|B_e|+|(Hx)_e|)=o(1)\) 一致。实际标准化均值与 \(\sqrt\lambda Hx\) 的二范数差至多
\[
       C\epsilon \max_e (|B_e|+|(Hx)_e|)\,\sqrt\lambda\|Hx\|.
\]
这由矩阵指数导数在零处为恒等和二阶导数有界得到。由 (37)，\(\lambda\|H\|^2=o(1)\)，\(\lambda\operatorname{tr}H^*H=O(1)\)。所以标准高斯下 \(E\exp(\lambda\|Hz\|^2)\) 一致有界，按对角化逐因子积分即可。对 (39) 用熵不等式 \(E_P F\le D(P\Vert Q)+\log E_Q e^F\)，得到 \(\lambda E\|Hz\|^2\le C\)。将 \(x\) 换为 \(z\) 另付 \(o(1)\) 的均方误差。Gaussian 均值差的相对熵是该平方误差的一半，证 (40)。

对 (40) 的两边同作一个独立、共同的 Haar 伴随旋转，只改 \(z\)，保持 \(C,Y'\) 原样。因为 \(\Pi_w\) 不读这个旋转，左边所需联合读数不变。右边对独立参考律
\(Q_0=\mathcal L(C)\gamma_m(dz)\gamma(dY')\)
的密度为
\[
   L=\int_G \exp\{\sqrt\lambda\langle Y',H(\operatorname{Ad}_u z)\rangle
                                      -\lambda\|Hz\|^2/2\}\,du .     \tag{41}
\]
给出旋转后的 \(z\) 只是取上界。这里没有要求它可以由原轨道确定。将左侧的旋转后联合律记为 \(P_*\)，有 \(D(P_*\Vert LQ_0)=o(1)\)。

在 \(Q_0\) 下，若按颜色取列 \(z_\alpha\)，则
\[
      \lambda \langle H_0 z_\alpha,H_0 z_\gamma\rangle
                     \ \longrightarrow\ \kappa\delta_{\alpha\gamma}
                       \quad\text{在 } L^2 .
\]
其方差由 \(C\lambda^2\operatorname{tr}((H_0^*H_0)^2)=o(1)\) 控制，这里迹内的平方指算子平方，由 (37) 得到。故给定 \(z\) 后的高斯线性表
\((\sqrt\lambda\langle Y'_\alpha,H_0 z_\gamma\rangle)_{\alpha,\gamma}\)
趋于 \(\sqrt\kappa Z\)。\(Y'\) 取 Lie 方向，其余坐标不贡献。由此 \(L\Rightarrow \Lambda_\kappa(Z)\)。另有 \(E_{Q_0}L^2\le E_\gamma e^{\lambda\|Hz\|^2}\le C\)。旋转后 \(z\) 边缘仍标准，\(Y'\) 边缘为 \(N(0,I+\lambda HH^*)\)，后者到标准高斯的 KL 至多 \(C\lambda^2\operatorname{tr}((H^*H)^2)=o(1)\)。所以 \(P_*\) 的两边缘乘积到 \(Q_0\) 的总变差趋零。这给 (36) 的总变差上端。

信息上端由 \(I_{P_*}(z;C,Y')\le D(P_*\Vert Q_0)\) 得到。具体地，
\[
             D(P_*\Vert Q_0)=o(1)+E_{P_*}\log L
                              =o(1)+E_{Q_0} L\log L .
\]
第二步可先截断 \(\log L\) 再用 Pinsker。因为
\(E_{LQ_0}e^{|\log L|}\le1+E_{Q_0}L^2\)，在尾部用熵不等式于 \(\tfrac12|\log L|1_{|\log L|>K}\)，一致代价至多 \(2D(P_*\Vert LQ_0)+O(e^{-K/2})\)。\(L\log L\) 的期望由二阶矩界收敛。最后丢弃 \(C\) 的额外部分、恢复 \(Y\)，用 (19) 后面的失败位论证补回 \(o(1)\) 的信息成本。总变差对失败位也只付 \(O(\delta)\)。这给出了两项上端。

## 4　不用额外变量的可测下界

只看盒内原边记录。先把一条记录分成两个独立噪声版本，精度 \(t_0=o(t)\) 和 \(t_1=t-t_0\)，取 \(w\ell/\sqrt{t_0}\to0\)，在当前假设下可行。用 Brownian 桥在时刻 \(t_0\) 补抽并取前后两段增量，就是从报告作同一个随机化。对盒内每个正面 \(p\)，取从共同根到基点的一条固定长度至多 \(4w\) 的路。记其真路积为 \(T_p\)，对第一份报告取逐边酉极分解后的路积 \(\widehat T_p\)。置
\[
  X_p=\sqrt\beta\,\Pi(T_p U_p T_p^*),\qquad
  Y_p^\circ=\sqrt{t_1}\,\Pi\!\left(
          \widehat T_p \left(\prod_{e\in p}Y^{(1)}_e/t_1\right)
                                                \widehat T_p^*\right).
\]
\(\Pi\) 为环境到 Lie 的正交投影，逆向用共轭转置。面重叠无妨，第一份噪声和第二份独立。

固定 \(N\)，取 (38) 的有限距离算子
\(A_N=\mathrm d^*\sum_{r=0}^{N-1}(I-\Delta/16)^r/16\)，
故 \(L_N=A_N\mathrm d\)。只保留其距盒边界至少 \(N+3\) 的输出边。计算
\[
            M_N=\sqrt\lambda\sum_e
                     (A_NY^\circ)_e\otimes(A_N X)_e .               \tag{42}
\]
对 \(M_N\) 使用任何左右独立伴随旋转下不变的有界连续函数，均为允许的观测。原因是两套路径分别只在根处保留各自的共轭。第一套原场的所有此类值由 \(O_w\) 确定，第二套只用报告。酉极分解对左右酉乘等变。

令 \(\int_k\) 为四维频率环面上归一积分。对于上述不变函数，(42) 的极限可按以下两个高斯表计算，
\[
 \begin{array}{c|c}
 P& c_N I_g+\sqrt{v_N}\,Z\\
 Q& \sqrt{v_N}\,Z
 \end{array}
 \quad
 c_N=3 b\int_k\frac{f_N(k)^2}{|D(k)|^2},\qquad
 v_N=3 b\int_k\frac{f_N(k)^4}{|D(k)|^2}.                            \tag{43}
\]
下面给出细节。先由 (20) 将真实轨道换成 (21) 的参考输入，误差在总变差趋零。在 \(P\) 下两边共用此输入，在 \(Q\) 下独立取两份。给定输入后生成记录，因上述两侧不变性和高斯等距性可分别使用参考代表。令 \(B_1,B_2\) 为这两套参考 Lie 边表。在其高概率事件上
\[
 X_p=(\mathrm d B_1)_p+o(1),\qquad
 E[Y_p^\circ\mid B_2,Y^{(0)}]
       =\sqrt{t_1/\beta}\,((\mathrm d B_2)_p+o(1))
\]
逐面一致。误差上端可取
\(C\epsilon w\ell^4+Cw\ell^3/\sqrt{t_0}\)。在选 \(t_0\) 时可令两项趋零，因为 \(C_1\) 足够大。这里真路在代表上距一至多 \(Cw\epsilon\ell^2\)，第一份报告的酉路积再付 \(Cw\ell/\sqrt{t_0}\)。由 \(E\sum_p|(\mathrm d B_j)_p|^2=O(w^4)\) 可对总误差用 Cauchy。

将第二份报告的四因子积按噪声次数展开。一次项以外的随机项均为条件中心，单面的条件二矩为 \(O(1/t_1)\)。一次项可换成 \((\mathrm d\xi)_p\)，\(\xi\) 为独立标准 Lie 高斯边表。因为在代表中各乘积因子及外路积一致接近单位，投影后的系数误差为 \(o(1)\)，逆向噪声投影给负号。这些带噪误差在给两套原场和第一份报告后，原面不共边时独立。\(N\) 固定，每项只与 \(O_N(1)\) 项相关。在 (42) 中的条件二矩费用至多 \(o(1) C_N\lambda\sum_p |X_p|^2=o_{\mathbb P}(1)\)。因此 (42) 在代表上可换为
\[
   \sqrt{\lambda t_1/\beta}\sum_e
           (L_N B_2)_e\otimes(L_N B_1)_e
       +\sqrt\lambda\sum_e (L_N\xi)_e\otimes(L_N B_1)_e .
\]
\(L_N\) 的各保留行都是支撑在盒内的闭流，故 \(L_N B_j\) 的协方差正是全格 \(L_NG_0 L_N^*\) 的相应限制。固定 \(N\) 时其乘子一致有界。第一和由高斯二次型计算趋于 \(P\) 下 \(c_N I_g\) 或 \(Q\) 下零。第二和给定 \(B_1\) 后为高斯，协方差趋于 \(v_N I_{g^2}\)。计算期望时逐方向求和，横向投影的迹为三；第二项另多 \(L_NL_N^*\) 的乘子。两项的相应二次表方差均至多 \(C_N\lambda^2 w^4=o(1)\)，来自有界算子范数及行数 \(O(w^4)\)。忽略边缘厚 \(O_N(1)\) 的行对期望至多花 \(C_N\lambda w^3=o(1)\)。由此得 (43)。

最后 \(N\to\infty\)，由支配收敛 \(c_N,v_N\to\kappa\)。令
\(L_\kappa(M)=\int\exp(\langle M,\operatorname{Ad}_u\rangle_{\rm HS}-\kappa g/2)\,du\)。
它在左右独立的伴随旋转下不变。在此类函数上，均值为 \(\kappa I_g\) 的试验等价于对均值作一次 Haar 左旋转。相对于 \(\sqrt\kappa Z\)，后一试验的似然恰为 \(L_\kappa(M)\)。用连续截断逼近 \(1_{L_\kappa>1}\) 给 (36) 总变差下端；用有界双端截断的 \(\log L_\kappa\) 在
\(D(P\Vert Q)\ge E_P f-\log E_Q e^f\)
中取极限给信息下端。每次先固定截断和 \(N\)，再取原格细化极限，不要求高维弱收敛自动给出相对熵收敛。

## 5　简单群的弱信号系数

若 Lie 代数简单，其伴随作用无固定向量，且任意不变双线性型为内积的倍数，见 [LOW §4](LOW.md)。于是对标准实高斯表，在每个固定 \(L^p\) 中
\[
 \Lambda_\kappa(Z)
      =1+\frac{\kappa}{2}\left(\frac{|Z|_{\rm HS}^2}{g}-g\right)
                                      +O(\kappa^{3/2}).
\]
用 \(|\operatorname{Ad}_u|_{\rm HS}^2=g\) 展开指数，可积余项由高斯指数矩控制。结合 \(|Z|^2\) 为 \(g^2\) 自由度卡方，
\[
  E\Lambda_\kappa\log\Lambda_\kappa
           =\kappa^2/4+O(\kappa^{5/2}),\qquad
  E(1-\Lambda_\kappa)_+
           =\frac{\kappa}{4g}E\big||Z|^2-g^2\big|+O(\kappa^{3/2}).
\]
第一式可用 \(x\log x=(x-1)+(x-1)^2/2+O(|x-1|^3)\) 在 \(x\ge0\) 的统一余项。这里先取 (36) 的临界极限，再让 \(\kappa\downarrow0\)。若只把极限试验换为一维平凡伴随作用，则信息为 \(\kappa/2\)，说明共同根旋转在第一项上的实际影响。
