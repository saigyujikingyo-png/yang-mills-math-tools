# 一个低能窗就能检验原热圆的能量方差

这里给出独立的短证明，不需要斜切、光滑核、局部梯度或谱密度。它直接处理同一真实热转移上的跃迁。记 \(R\) 为四维方盒的物理边长，取时间轴转移 \(T\) 含 Gauss 平均，按最大本征值归一。只在正谱上写 \(T=e^{-aH}\)。令
\[
 H|i\rangle=E_i|i\rangle,\quad Z(u)=\sum_i e^{-u E_i},\quad
 \nu_u(i)=e^{-uE_i}/Z(u),\quad S(u)=\log Z(u).
\]
谱计重数，不能先对每个能量值均匀抽一次。以下 \(u\) 可取任意有有限热迹的正时间。物理配分给 \(F(u)=S(u)+u\lambda\)，不需显式计算真空项 \(\lambda\)。

## 1　同一带核的两端

按[第 61 轮输入](../relative-pressure61/INPUT.md)及[有界差源的热带 (29)–(30)](../innovations60/README.md)，若任一指定支撑相的 \((0,g)\) 有谱，可取
\(0<\epsilon<g_1<g,\ q>0\)，在所取一切充分大 \(R\) 和各盒一切充分细的原格上有一实带词 \(U\)。\(|U|\le1\)，插入核 \(B\) 按其时间宽度 \(w\) 用同一真空因子归一，且
\[
 |B(x,y)|\le K_w(x,y),\qquad K_w=T^{w/a}.
\]
允许读数依赖带内全部原场及两端面。固定宽度可取 \(w=2\)，\(p=R/w\) 为偶整数。若实际支架较短，从一开始就选长为 \(w=2\) 的真实格点带包住它。沿用原构造的 \(R\in4\mathbb N\)，不在非整数格点上使用插入支配。记
\[
 \alpha=1-2/p,\quad L=\alpha R=R-2w,\quad
 \omega_{ij}=E_j-E_i,\quad \mathcal I=\{(i,j):\epsilon\le\omega_{ij}\le g_1\}.
\]
对任一给定原群只需在一条原轨迹上使用这些常数。定义
\[
 c_{ij}=\frac{e^{-LE_i}|B_{ji}|^2}{Z(R)},\qquad
 c'_{ij}=\frac{e^{-LE_j}|B_{ji}|^2}{Z(R)}
          =e^{-L\omega_{ij}}c_{ij},\qquad
 \sum_{\mathcal I} c_{ij}\ge q .                                    \tag{15}
\]
这是 [WINDOW (7)](WINDOW.md) 的正能差部分。由 \(Q_4>e^{-4g_0}Q_0\) 和共同下端，取 \(g_0<g_1\)。时间差排除反向热跃迁和极靠近零的正跃迁，故得到 (15)。\(U\) 自身可包含一次时间差。若先对它的底源得到正权，在 \([\epsilon,g_1]\) 上乘子的正下端保留该权。这个步骤只需要在两个短时距做固定精度的逼近。

因 \(p\) 是偶整数，完全在真实格点闭合正反插入，逐核取绝对值得
\[
             \operatorname{Tr}(B^*B)^{p/2}
                  \le\operatorname{Tr} K_w^p=Z(R).
\]
对任意非负数列 \(u_i\) 用 Schatten Hölder 得
\[
 \boxed{\quad
 \sum c_{ij}u_i^\alpha\le (E_{\nu_R}u)^\alpha,\qquad
 \sum c'_{ij}u_j^\alpha\le (E_{\nu_R}u)^\alpha .\quad}               \tag{16}
\]
的确，第一式左端为 \(\operatorname{Tr}[(K_R u)^\alpha B^*B]/Z(R)\)，两指数为 \(1/\alpha,p/2\)。第二式用 \(BB^*\)。无界 \(u\) 由截断单调通过。若有零谱，单独压到正谱不会增大 Schatten 范数。特别 \(\sum c,\sum c'\le1\)。这里不需要所有位置的核线性独立，不需要给 \(E_i\) 本身设上限。

## 2　两个圆及两张真实空间片

记
\[
 \mathcal H(t,R)=
  \left(\sum_i(\sqrt{\nu_t(i)}-\sqrt{\nu_R(i)})^2\right)^{1/2},
 \qquad f_i=\sqrt{\nu_t(i)/\nu_R(i)}.
\]
取 \(s=R-t>0\)。在正跃迁上恒有
\[
 1-e^{-s\omega_{ij}/2}=(1-f_i)+e^{-s\omega_{ij}/2}(f_j-1).
\]
按 \(c\,1_{\mathcal I}\) 取 \(2\alpha\) 次范数。对大盒 \(p\ge4\)，\(2\alpha\ge1\)，可以使用三角不等式。第一项由 (16) 上控为 \(\mathcal H(t,R)\)。第二项用
\(c_{ij}e^{-\alpha s\omega_{ij}}=c'_{ij}e^{\alpha t\omega_{ij}}\)，
故其范数至多 \(e^{tg_1/2}\mathcal H(t,R)\)。取 \(s<0\) 时将分解中的 \(i,j\) 交换，第一项按 \(j\) 收 \(e^{Rg_1/2}\)，另一项按 \(i\) 至多收一。得到
\[
 \boxed{\qquad
 \mathcal H(t,R)\ \ge\
 \frac{q^{1/(2\alpha)}(1-e^{-|R-t|\epsilon/2})}
                         {1+e^{g_1\min(t,R)/2}} .\qquad}          \tag{17}
\]
两端很近时仍保持一阶小量。证明没有把任何 Gibbs 均值当作零能。

若 \(t,R\) 均为偶数格步，长 \(u\) 的普通圆上两张完整对径空间片的联合密度为
\[
          p_u(x,y)=K_{u/2}(x,y)^2/Z(u).
\]
这是对闭圆其余链接按真实 Haar 律积分后的概率密度。保留同一空间、格距、耦合和坐标。由于核逐点正，**原片 Hellinger 距离与能谱 Hellinger 距离完全相等**，
\[
 \begin{split}
  1-\tfrac12\mathcal H(t,R)^2
   &=\int\sqrt{p_t p_R}
     =\frac{Z((R+t)/2)}{\sqrt{Z(t)Z(R)}}\\
   &=\exp\left\{-\tfrac12
                [F(t)+F(R)-2F((R+t)/2)]\right\}.                  \tag{18}
 \end{split}
\]
前两个等号分别是同一空间上的实核乘积积分及同一 \(H\) 的谱迹。若只读一张片、部分空间或若干环，数据处理只给距离的**下端**。用部分观测上端代替全片上端会把方向颠倒。末式对实谱幂仍可用，此时不声称存在对应的实格分布。

写 \(\mathcal L_R(t)=F(t)+F(R)-2F((R+t)/2)\)。由 (17)–(18) 和 \(1-e^{-v}\le v\)，
\[
  \mathcal L_R(t)\ge\mathcal H(t,R)^2
    \ge c\,\min(1,(t-R)^2)\exp[-g_1\min(t,R)] .                    \tag{19}
\]
这里可取 \(c=q^2(1-e^{-\epsilon/2})^2/4\)。同一结论适用于任一方向的能谱相对熵、任一方向的真实对径片相对熵，因为它们均至少为负二倍对数亲和度。对 \(t\le R\) 由凸性还有
\(J_R(t)\ge\mathcal L_R(t)\)，用 \([(R+t)/2,R]\) 的割线与 \([R,2R-t]\) 的割线比较即可。由此独立恢复 [WINDOW (11)](WINDOW.md)，并且只须用**至多原长度的三个周期**。

## 3　在原时刻只用能量方差

对任意实 \(m\)，在 (15) 的同一带用
\(\epsilon\le|E_i-m|+|E_j-m|\)，按完全相同的 \(2\alpha\) 次范数和 (16)，得
\[
  \boxed{\qquad
 \sqrt{\operatorname{Var}_{\nu_R} E}
 \ \ge\ \frac{\epsilon q^{1/(2\alpha)}}{1+e^{R g_1/2}} .
 \qquad}                                                           \tag{20}
\]
最后取 \(m=E_{\nu_R}E\)。此时 \(F''(R)=S''(R)=\operatorname{Var}_{\nu_R}E\)，导数按同一正转移的谱幂计算。裸耦合保持不变。对裸耦合求二次导数对应另一种量。

更一般，若 \(h>0\) 且 \(E_{\nu_R}|E|^h\) 有限，取 \(u_i=|E_i-m|^h\)，在带上用
\(\epsilon^{h\alpha}\le 2^{(h\alpha-1)_+}(|E_i-m|^{h\alpha}+|E_j-m|^{h\alpha})\)，得到
\[
  \inf_m E_{\nu_R}|E-m|^h
    \ge\epsilon^h
       \left[\frac{q\,2^{-(h\alpha-1)_+}}{1+e^{\alpha Rg_1}}\right]^{1/\alpha}.
                                                                        \tag{21}
\]
取指示函数还得，任意长度严格小于 \(\epsilon\) 的区间 \(I\)，
\[
        \nu_R(I^c)\ge
             [q/(1+e^{\alpha Rg_1})]^{1/\alpha}.                    \tag{22}
\]
这种集中性下端允许 \(I\) 的位置、能量原点及公共简并度随细化和体积而变。

## 4　逐相推论

取合格体积子列，每盒取任意细的原格。若有 \(u_R\) 同时上控下列某一个量，则每个支撑相都有
\[
                \Delta_\xi\ge\limsup_R\frac{\log(1/u_R)}{R}.
                                                                        \tag{23}
\]
* 原时刻的 \(F''(R)\)，任意固定阶数的 (21) 左端，或某个宽度趋零区间外的热质量。
* \(t_R/R\to1,\ t_R\ne R\) 时，\(\mathcal H(t_R,R)^2\) 或 \(\mathcal L_R(t_R)\) 除以 \(\min(1,(t_R-R)^2)\)。取 \(t_R=R\pm2a\) 也有效，可让 \(t_R\) 在每个固定盒随细化改变。
* 更一般，若上端约束的是 (19) 除去 \(\min(1,(t_R-R)^2)\)，且 \(\min(R,t_R)\to\infty\)，则 (23) 右侧的分母可换成 \(\min(t_R,R)\)。先固定 \(R\) 再细化时，若 \(t_R\) 随格点取整，就用其物理极限或共同上端。

证明均为开窗反证。若某一支撑相在 \((0,g)\) 有谱，则用该相的固定 \(g_1<g\) 及常数，沿整个提取套 (19)–(22)。任取严格大于该相谱底的 \(g\) 即得，允许谱底不是本征值。只在右端为正时给出新的下界。没有要求从单独的热圆态重建该相。

**与三片法的关系。** 本页只从正窗导出一个位置的必要条件。若直接对 \(M\) 个位置分别套 (16)，三角不等式的两端可同时增长 \(M\) 倍。要取得三维体积增益，[真实的双带 Fisher 估计](../innovations62/DOUBLE.md)保留同一幅度成本的方差，能与[空间镜对](../relative-pressure61/MIRROR.md)合用。时间谱和单位置见证本身不提供这份空间增益。
