# 四条分离时间带直接给出低能试量

2026-12-17，EX110–118。下面在 [TRIPLE.md](TRIPLE.md) 的基础上另证 EX96，并给出显式的标量试量。额外调用 [B12](../physical-bands140/README.md) 在**固定正宽**上的同号比较。此法避开一形式分部，因而也可独立核对正窗的结论。保留 EX98–102 的原律、尺度、完整 Gauss 热迹和真桥。在所用长度 \(s\) 上，EX98 的第二项按 B1 扩至 \(1/8\le s\le1/3\)，方法相同。

**结论。** 任取 \(R\ge2\)，存在同一原场上的标量试表 \(0\le F_j\le1\)，使
\[
 \boxed{\quad
     \sum_j\|F_j-I_j\|^2\le C R^{7/10}/X,\qquad
     \sum_j\|{\cal D}F_j\|^2\le {C\over XL^2\log R}.
 \quad}                                                         \tag{EX110}
\]
不要求 \(R\le X\)。有意义的低误差选择包括 \(R=X\) 或任意很慢发散的量。试表可再作全平移和点规平均，原误差按 FO1 只加常数倍，型能不增。原试表不要求正号支撑互斥或逐点和为一。第 4 节在同批好号上恢复互斥平台，保留原 \(O(1)\) 的归一误差。

## 1　四个短源

中心取 \(t_h=(h-1)L/4,\ h=1,2,3,4\)。在 \(t_h\pm\lfloor L/16\rfloor\) 用原 B11 的同一个函数取 \(I_{h,j}\)。原 \(I_j\) 仍在 \(\pm L/8\)，为了比较加入
\[
    d_j=\sum_h E|I_{h,j}-I_j|^2+\sum_{h<l}E|I_{h,j}-I_{l,j}|^2,
       \qquad \sum_j d_j\le C/X .                               \tag{EX111}
\]
B12 用的间距为 \(2\lfloor L/16\rfloor/L\to1/8\)，无宽度趋零的常数问题。各短源无需具有与原 \(p_j\) 完全相同的边缘。

改取 \({\cal K}=[10L/128,12L/128]\cap\mathbb Z\)，\(n=|{\cal K}|\asymp L\)。四处的跨面读数都在半径 \(12L/128+1\) 的闭时间带内，各带间均有固定正隙。照 EX100–103 取 \(g_{h,j},\ J_j=\prod_h I_{h,j}\)，暂记 \(\widetilde F_j=1-\prod_h g_{h,j}\)。EX103 的两式原样成立，只把三份乘积换成四份，且 \(I_j\) 由 EX111 另作一次比较。

照 EX104–105 定义四份 \(b_{hj}\)，选
\(\mathcal J=\{j:\max_{h\le4} b_{hj}\le\tau\}\)，仍只有 \(C/(\varepsilon\tau)\) 个坏号。对每个 \(h\) 置
\[
        Y_{h,j}=\prod_{l\ne h} I_{l,j}g_{l,j}^2 .
\]
它在第 \(h\) 处所有切口的外部，且全体 \(Y_{h,j}\) 的普通费用满足
\[
 \boxed{\qquad
   \sum_{j\in\mathcal J} E_\rho Y_{h,j}
                  \le {C\sqrt\tau\over X\varepsilon}.
 \qquad}                                                        \tag{EX112}
\]
这就是 EX106 的三份真迹。删去任一处后，余下三处依然是正距分离的真实闭带，中间较长的空隙按算子范数控制。没有对被删那一处另筛列。

## 2　三份插入核给第四份导数付费

关键是 EX102 对任何 \(0\le Y\le1\) 且只读全部切口外侧的权都成立，证明只在外热核的积分中乘这个权。\(Y_{h,j}\) 由其他三段的原边完全确定，满足这一条件。取 \(\phi\) 同 EX103，令 \(g(t)=|\phi'(1-t)|^2\)。铰链差的正端逐点至多一，故 EX102 及逐边入射次数给
\[
 E_\rho Y_{h,j}|{\cal D}g_{h,j}|^2
   \le {C\over n^2} E_\rho Y_{h,j}
                  \int_0^1|\phi'(1-t)|^2dt
   \le {C\over L^2\varepsilon l_*^2} E_\rho Y_{h,j} .
\]
此处没有求导 \(Y_{h,j}\)。乘积法则给
\(J_j|{\cal D}\widetilde F_j|^2\le4\sum_h Y_{h,j}|{\cal D}g_{h,j}|^2\)。
在 \(1-J_j\) 上依然用 EX103。合并 EX111、112 得
\[
      \sum_{j\in{\cal J}}\|{\cal D}\widetilde F_j\|^2
       \le {C\over XL^2}
             \left(l_*^{-1}+{\sqrt\tau\over\varepsilon^2 l_*^2}\right).
                                                               \tag{EX113}
\]
取 \(F_j=\widetilde F_j\) 于好号，余下置零。平方误差为
\(C X^{-1}(\varepsilon^{-2}+(\varepsilon\tau)^{-1})\) 以内。
设 \(\varepsilon=\tfrac12 R^{-1/10},\ \tau=R^{-3/5}\)，则
\(l_*=(\log R)/10,\ \sqrt\tau/\varepsilon^2=4R^{-1/10}\)，得 EX110。试量在型域即可，如需光滑版本，可在每个有限原格用正时间趋零的原标量热流同时逼近，保留取值范围和同阶上端。

## 3　谱结论与误差余量

对 \(Y=\min(E_0,X/R)\)，由 \(Y\le E_0,\ Y\le(X/R){\rm Id}\) 直接有
\[
    \sum_j\langle I_j,YI_j\rangle
       \le 2Z_*\sum_j\|{\cal D}F_j\|^2+
            {2X\over R}\sum_j\|F_j-I_j\|^2
       \le C[(\log R)^{-1}+R^{-3/10}].
\]
这另证 EX96。若 \(\mathsf F\) 的列为平均后的 \(F_j/\sqrt{p_j}\)，则
\[
    \|\mathsf F-\mathsf A\|_{\rm HS}^2\le C R^{7/10},\qquad
       L^2\|{\cal D}\mathsf F\|_{\rm HS}^2\le C/\log R .          \tag{EX114}
\]
允许任意预定的发散误差余量就能使后一项趋零。没有把前一项报为 \(O(1)\) 同时让后一项消失。原 (55) 所需的 \(O(1)\) 仍取原表，EX96 直接约束同一原硬号的谱，故 EX109 可在原 \(Q\) 和相同的两片上读取。


## 4　同批保留原来的 \(O(1)\) 归一平方误差，并恢复互斥平台

EX114 可以在删去 \(o(X)\) 个原指标后显著加强。关键是 \(\phi(1-\pi)=1\) 在 \(\pi\le1/2\) 恒成立，故在 \(I_{h,j}=0\) 上的误差不必按 \(\varepsilon^{-1}\) 放大。具体地，
\[
  E_\rho(1-I_{h,j})(1-g_{h,j})^2
    \le E(1-\pi){\bf1}_{\pi>1/2}
    \le 2E\pi(1-\pi)\le 2d_j .
\]
在四个短源和原号不全相同的事件，按 \(d_j\) 收。全为零时用
\(0\le1-\prod_h g_{h,j}\le\sum_h(1-g_{h,j})\)。全为一时，平方误差按 EX112 控制，丢掉任意一个 \(g_{h,j}^2\) 即可。于是 EX113 的同一批有
\[
   |\mathcal J^c|\le C R^{7/10},\qquad
   \sum_{j\in\mathcal J}\|F_j-I_j\|^2\le C/X .                    \tag{EX115}
\]
特别取 \(R=X\)，可保留 \(X-O(X^{7/10})\) 个原指标。全平移和点规平均按 FO1 仍有这份好号上端。先作此平均，记好号向量为 \(F\)，再用
\[
    r_j=\frac{F_j^2}{1/8+\sum_{l\in\mathcal J}F_l^2},\qquad
       h_j=\psi(r_j),\qquad
       w_j^{\rm new}=h_j^2,\qquad
       w_0^{\rm new}=1-\sum_{j\in\mathcal J}h_j^2 .
\]
\(\psi\) 取 \(\sin(\pi s/2)\)，其中 \(s\) 是从 \(3/5\) 至 \(4/5\) 平滑升零至一的台阶。因 \(\sum r_j\le1\)，正号闭支撑互斥。补号平方根可逐点写为
\(1+\sum_j[\cos(\pi s(r_j)/2)-1]\)，同时至多一项变化。先将 \(F\) 用充分短的原标量热流光滑化可使全部平台光滑，误差增加至多固定倍数，保持对称和同一好号集。

从 \(F\) 到 \(r\) 的雅可比为对角项加秩一项，两项的算子范数都一致有界。也可先除 \((1/8+|F|^2)^{1/2}\)，再逐分量平方，每步均有维数无关的 Lipschitz 常数。映射在零向量和各独热向量的固定小邻域内给出对应的常值平台，因为 \(8/9>4/5\)。因此取 \(R=X\)，令 \(\mathsf H\) 的列为 \(h_j/\sqrt{p_j},\ j\in\mathcal J\)，有
\[
 \boxed{\begin{aligned}
 \|\mathsf H-\mathsf A|_{\mathcal J}\|_{\rm HS}^2&\le C,\qquad
 L^2\|{\cal D}\mathsf H\|_{\rm HS}^2\le C/\log X,\\
  \rho\{\exists j\in\mathcal J:\ h_j\ne I_j\}&\le C/X,\qquad
 \sum_{j\in\mathcal J\cup\{0\}}\|{\cal D}\sqrt{w_j^{\rm new}}\|^2
          \le C/(XL^2\log X).
 \end{aligned}}                                                 \tag{EX116}
\]
事件上端直接对 EX115 的欧氏平方误差用固定邻域和 Markov。若要等距列，先删除 \(\|h_j-I_j\|^2>p_j/4\) 的 \(O(1)\) 个号，再逐列除以 \(\|h_j\|\)；两条 HS 估计仍成立。没有对这些新平台宣称 CF3 的全部局部 KL 条件。若需要同时核 CF3 或 IR74，可与它们原有的同批号相交，保留原平台作各自的试验。

这也给第二个 \(p_*\) 的证明。好号用 EX116 和 \(1-e^{-E_0}\le E_0\) 收费，坏号用总质量 \(O(X^{-3/10})\)。对好号的原谱窗，投影 \(\mathsf H\) 本身在 \(E_0>X\) 的 HS 平方损失为 \(O(1/\log X)\)，回到原硬号还要付上述 \(O(1)\)。不能把这份小量移给原 (55) 的 \(X\) 倍两片投影损失。

## 5　只删原指标即可同时检查 (56) 和极慢窗

EX115–116 中只需将 \(R=X\) 改为 \(R=X^a\)，任意固定 \(0<a\le1\) 均可。于是坏号数可降到 \(O(X^{7a/10})\)，总归一梯度费用改为 \(O(1/(a\log X))\)。以下仍取 \(a=1\)。给 \(0<\omega\le1\)，从好号再删
\[
    \|\mathsf H_j-\mathsf A_j\|^2>{1\over\omega X}
       \quad\text{或}\quad
    Z_*\|{\cal D}\mathsf H_j\|^2>{1\over\omega\log X}
\]
的全部号。合计再删至多 \(C\omega X\) 个。对任意单位向量 \(z\) 支撑在余下的**原坐标**，有
\[
 \|\mathsf H z-\mathsf A z\|^2\le {2\over\omega X},\qquad
 Z_*\|{\cal D}\mathsf H z\|^2\le{1\over\omega\log X}.              \tag{EX117}
\]
第一项因为两个表在同一场上各至多一个正号非零，第二项因为互斥平台的梯度没有交叉。仍用原 \(f_z=Q\mathsf A z\)，平移和点规不变的 \(\mathsf H z\) 在 \(1-Q\) 上的平方至多 \(1/(\omega X\log X)\)。于是
\[
 \boxed{\begin{aligned}
 \|f_z-\mathsf A z\|^2+\|(1-\Pi_{\mathcal S})f_z\|^2+
      L^2\|{\cal D}f_z\|^2&\le C/(\omega X),\\
 \langle \mathsf A z,\min(E_0,1)\mathsf A z\rangle
     +\langle f_z,\min(E_0,1)f_z\rangle
           &\le C/(\omega\log X).
 \end{aligned}}                                                  \tag{EX118}
\]
第一行的梯度用 \(Q\) 内 \(E_0\le X\) 支付两表差，再加平台费用。第二行先用 \(\min(E_0,1)\le1\) 付差，再用 \(\min(E_0,1)\le E_0\) 付平台，\(Q\) 与谱乘子对易。若也要 \(\mathsf A'\) 的同批误差，只需同一次筛选中加入逐号 \(d_j/p_j\le 1/(\omega X)\)，其中 \(d_j\) 取原 EX45 的两端差，另损 \(O(\omega X)\) 列。给定任意小比例先固定 \(\omega\)，即可在同一批原指标上同时有 (56) 与对数衰减。取 \(\omega=(\log X)^{-1/3}\)，则可在 \(X-O(X/(\log X)^{1/3})\) 个原坐标上，统一将 \(E_0>(\log X)^{-1/3}\) 的原号平方损失压至 \(O((\log X)^{-1/3})\)。此时第一行保留 \(1/\omega\) 因子。
