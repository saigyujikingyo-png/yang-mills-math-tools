# 弱裸耦合下保持短周期的压力误差

取固定正维紧矩阵 Lie 群，忠实酉表示，四维各向同性 Wilson 作用、概率 Haar 积分及完整 Gauss 投影。每个几何面收一次 \(s(P)=1-\operatorname{ReTr}(P)/q\)，群的实维数为 \(g\)。对三个空间格周期 \(X_i\) 记 \(V=X_1X_2X_3\)，原转移除以最大本征值后记为 \(T\)。本页的 \(n\) 表格步数，\(S(n)=\log\operatorname{Tr}T^n,\ S_2(n)=2S(n)-S(2n)\)。物理时距为 \(na\)。

## 1　结论和已有尺度

令 \(h=\log(2+\beta)\)，取充分小的群相关常数 \(c>0\) 及
\[
     M=2\left\lfloor c\,\frac{\beta^{1/4}}{\sqrt h}\right\rfloor ,
     \qquad \zeta=\beta^{-3/4} h^{5/2}.
\]
只考虑充分大的 \(\beta\)，故 \(M\ge8\)。若全部 \(X_i\ge M\)，则对**所有整数 \(n\ge3\)** 有
\[
 \boxed{\quad
 \left|\frac{S(n)}{V}-2g J_n\right|\le C_G\zeta,\qquad
     0\le S(n)\le S_2(n)\le C_G V(n^{-3}+\zeta) ,
       \quad}                                                       \tag{41}
\]
其中
\[
  \omega(p)=2\operatorname{arsinh}\!\left(\sqrt{\sum_{j=1}^3\sin^2(p_j/2)}\right),
  \qquad J_n=\int_{[-\pi,\pi]^3}
        -\log(1-e^{-n\omega(p)})\,\frac{d^3 p}{(2\pi)^3}.
\]
相同的误差还适用于
\[
 \left|\frac{S(n)-S(r)}{V}-2g(J_n-J_r)\right|\le C'_G\zeta
                                     \quad(n,r\text{ 都至少三步}).  \tag{42}
\]
这里不更改空间尺寸和裸耦合。无论时间周期多长，(41) 的总余项不再乘时间格数。

对照 [charge-pressure56 (1)–(4)](../charge-pressure56/README.md)，此前所有长圆的单位空间体积误差为
\(C_G\beta^{-3/16}h^{15/16}\)，短圆另可用 \(C_G n\beta^{-1/4}h^{5/4}\)。
式 (41) 改进了这两项在大 \(\beta\) 下的幂。主要变化是在辅助周期环面上对所有边同时解高模规范，只有固定个数的低模和规范余方向需要另付对数。随后只沿长轴延伸，始终保持短轴的真实周长。

## 2　取辅助盒的同一主项

令 \(m=M/2\)。选 \(c\) 足够小使 [CHART (10)](CHART.md) 成立。对任一 \(3\le n\le M\) 和 \(m\le l_i\le M\)，[ANISO (28)](ANISO.md) 和 [LOWER (38)](LOWER.md) 合成
\[
  \left|\log Z^{\rm raw}_\beta(n;l_1,l_2,l_3)
                  -n l_1 l_2 l_3 f_n^0\right|\le C_G h,\qquad
         f_n^0=3a_G-\tfrac{3g}{2}\log\beta-g I_n .                 \tag{43}
\]
所有周期均为整数格步，\(a_G=\log j_G+\tfrac g2\log(2\pi)\) 只依 Haar 密度及表示。\(I_n\) 如 ANISO 的短轴积分。该式同时允许其中一、二、三个长轴取 \(M\)，不要求每一长轴都相同。

将第一个长轴读为时间，写 \(S_{2,x}(m;n,M,M)\) 表原空间尺寸 \(n,M,M\) 时的二阶热熵。由原配分的周期置换及 \(M=2m\)，
\[
          0\le S_{2,x}(m;n,M,M)
         =2\log Z^{\rm raw}_\beta(n;m,M,M)
                    -\log Z^{\rm raw}_\beta(n;M,M,M)
         \le C h .                                                  \tag{44}
\]
两份 \(f_n^0\) 的体积系数完全相同。上端对任意 \(3\le n\le M\) 一致。

## 3　沿长轴的双向误差

固定刚才的热轴 \(x\)，把任一条其余长度 \(M\) 的轴延长到 \(Y\ge M\)。设
\(Q=Z^{\rm raw}_\beta(x=M)/Z^{\rm raw}_\beta(x=m)^2=e^{-S_{2,x}(m)}\)。
沿待增轴读原转移，在 \(x=M\) 的几何中记 \(m\) 步热概率为 \(w\)，在 \(x=m\) 的几何中记 \(M\) 步热概率为 \(z\)。因为
\(Z^{\rm raw}(x=M,\text{待增轴}=m)=Z^{\rm raw}(x=m,\text{待增轴}=M)\)，
有
\[
       Q=\sum_j w_j^2,\qquad
       Q_{\rm new}=\frac{\sum_j w_j^{Y/m}}{(\sum_j z_j^{Y/M})^2}
                  \ge Q^{Y/m-1}.
\]
最后用 \(Y/M\ge1\) 和以 \(w_j\) 为概率的 Jensen。这是 [pressure55 第 4 节](../pressure55/README.md) 的同轴延长，不需要小熵阈值。在 (44) 依次延长两个长度 \(M\) 的横轴，得到
\[
        S_x(M;n,Y,Z)\le S_{2,x}(m;n,Y,Z)
                              \le C h\, YZ/M^2\quad(Y,Z\ge M).     \tag{45}
\]
因 (44) 在 \(n=M\) 时也成立，可将三根横轴从 \(M,M,M\) 全部伸到 \(X_1,X_2,X_3\)，得到
\[
                          S(M)\le C h\,V/M^3 .                     \tag{46}
\]

对 \(3\le n\le M\)，把原短轴保留为 \(n\)，将一个长轴从 \(M\) 延长到 \(X\ge M\)，另两轴固定为 \(Y,Z\ge M\)。沿该长轴的原转移分别写首值和非负归一热谱。于是
\[
 \begin{split}
 0&\le \frac{\log Z^{\rm raw}_\beta(n;M,Y,Z)}{M Y Z}
           -\frac{\log Z^{\rm raw}_\beta(n;X,Y,Z)}{X Y Z}\\
   &= \frac1{YZ}\left[\frac{S_x(M;n,Y,Z)}M-\frac{S_x(X;n,Y,Z)}X\right]
         \le C h/M^3 .
 \end{split}
\]
这一行的两个首值相同，所以先抵消。三轴分别使用，再在 \(M^3\) 盒用 (43)，得
\[
   \left|\frac{\log Z^{\rm raw}_\beta(n;X_1,X_2,X_3)}V-n f_n^0\right|
                               \le C h/M^3 .                       \tag{47}
\]
这一步同时给大空间盒的上、下端，没有把任意大盒上的误差按四维体积相加。

## 4　消去真实真空值与能量计数

令 \(f_\infty=\log\lambda_0/V\)，\(\lambda_0\) 为原未归一转移的最大本征值。在 (47) 取 \(n=M\)，用 (46) 得
\[
           |f_\infty-f_M^0|\le C h/M^4 .
\]
由
\(\prod_{j=0}^{n-1}(2\cosh\omega-2\cos(2\pi j/n))=e^{n\omega}(1-e^{-n\omega})^2\)
可知 \(I_n=I_\infty-2J_n/n\)。这里 \(I_\infty\) 与 [HODGE (6)](HODGE.md) 相同，把时间角积分先作掉即得。由 \(\omega(p)\ge c|p|\)，\(0<J_n\le C n^{-3}\)。所以 \(f_M^0\) 与 \(3a_G-\tfrac{3g}2\log\beta-gI_\infty\) 的差为 \(O(M^{-4})\)。在 (47) 中扣除 \(n f_\infty\) 即得 \(3\le n\le M\) 的 (41)。对 \(n>M\)，\(S(n)\) 和 \(J_n\) 都非负递减，分别用 (46) 和 \(J_M\le C M^{-3}\) 即可。再用 \(h/M^3\asymp\zeta\) 和 \(S\le S_2\le2S\) 完成证明。

当 \(n\to\infty,\ n=o(\beta^{1/4}/h^{5/6})\)，有 \(n^3\zeta\to0\)。由 [charge-pressure56 (4)](../charge-pressure56/README.md) 同一积分，\(n^3 J_n\to\pi^2/90\)，所以
\[
       \frac{n^3}{V} S(n)\longrightarrow \frac{g\pi^2}{45},\qquad
       \frac{n^3}{V} S_2(n)\longrightarrow\frac{g\pi^2}{24}.         \tag{48}
\]
特别 \(n=\lfloor\beta^\alpha\rfloor\) 可取任意固定 \(0<\alpha<1/4\)。对 \(H_{\rm lat}=-\log T\) 的正谱部分，任意 \(0<E\le V\) 的累计计数还有
\[
  \log\operatorname{rank}{\bf1}_{[0,E]}(H_{\rm lat})
       \le C_G(V^{1/4}E^{3/4}+V\zeta).
\]
取 \(n=\max(3,\lceil(V/E)^{1/4}\rceil)\) 用 \(nE+S(n)\) 即得。此处的能量单位是格步。

沿十月原族，\(\beta\asymp\log(1/a),\ V=(R/a)^3\)。在固定 \(R\) 的物理时距 \(t>0\) 取 \(n\sim t/a\)，(41) 的 \(V\zeta\) 仍然发散，(42) 也保留同一余项。因而这条原作用上端还不能用于证明物理 \(C\log R\) 处的质量隙。
