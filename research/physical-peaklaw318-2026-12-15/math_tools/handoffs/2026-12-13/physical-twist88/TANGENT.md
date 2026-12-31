# 非负局部事件的角色系数

全程以普通周期配分 \(Z\) 归一。以下估计只用有界核、真实有向路径积分及格几何，不需要热迹极限。单个局部事件的角色系数在有限盒未必非负。这里先给它的实部一个显式负误差，再作有限群求和。

## 1　有余步时的切线估计

选任一坐标作演化轴，长度 \(n\) 为偶数，普通转移记为 \(T_i\)。令 \(K\) 是按同一真步权、同一积分空间，在每一步乘一个算子范数至多 1 的 \(d_0\) 维矩阵后得到的自伴核。矩阵可读取整步的两端片和内部时间边，反步取伴随。第 86 轮的部分置换、角色相位都在此类。允许件数随空间格变化。令 \(0\le Y\le1\) 是长 \(b\) 步内的一份实读数，可以同时读这 \(b\) 步的一切边。使它的插入核为 \(L\)，即在 \(K^b\) 的整段路径积分中乘 \(Y\)。无需令 \(L\) 自伴。对任意偶数 \(p\ge2\) 满足 \(p b\le n\)，
\[
    \boxed{\quad
    \Re\operatorname{Tr}(L K^{n-b})/Z
       \ \ge\ p^{-1}\{\operatorname{Tr}(K^n)/Z-d_0\}
       \ \ge -d_0/p .\quad}                                      \tag{T6}
\]
这里 \(Z=\operatorname{Tr}T_i^n\)。不同于只比较无插入配分的非负系数，此式适用于每一个局域指示，且与该指示的分箱无关。

置 \(r=n-pb\) 为非负偶数，\(Y_0=K^b-L\)。其步权被乘了 \(1-Y\)。沿 \(r\) 个原步和 \(p\) 个正反交替的长块展开闭迹，逐路径取矩阵迹绝对值，得到
\[
  0\le \operatorname{Tr}\!\left[K^r (Y_0^*Y_0)^{p/2}\right]
                         \le d_0 Z .
\]
左端非负因为 \(K^r\) 和另一因子半正且乘积可迹。\(r=0\) 时取恒等。以 \(K\) 的正交特征基 \(u_j\)、实根 \(\lambda_j\) 展开。对每个单位向量，谱 Jensen 后再用 Cauchy，
\[
 \langle u,(Y_0^*Y_0)^{p/2}u\rangle
       \ge \|Y_0 u\|^p\ge |\langle u,Y_0 u\rangle|^p .
\]
将 \(|z|^p\) 在 \(\lambda_j^b\) 的实切平面用于最后一项，乘 \(\lambda_j^r\) 后相加，得
\[
  d_0Z\ge \operatorname{Tr}K^n-p\Re\operatorname{Tr}(L K^{n-b}).
\]
这涵盖 \(K\) 的负本征值。各核在有限格有界，\(K,L\) 为 Hilbert–Schmidt，故所用迹可由有限秩截断验证。不能直接把带余步的迹宣称为关于插入系数的凸函数。

若需看虚部，改取 \(Y_0=K^b\pm i s L\)。逐段费用至多 \((1+s^2)^{1/2}\)，同一证明在 \(s=p^{-1/2}\) 给
\[
             |\Im\operatorname{Tr}(L K^{n-b})|/Z
                           \le e^{1/2} d_0/\sqrt p .              \tag{T7}
\]
主结论只用 (T6)。

## 2　只写原积分的全局记号

采用 [CUT](CUT.md) 的 \(F,A,f,k,M_F,\epsilon\)，仍是普通四维格。取 \(0\le Y\le1\) 支撑在空间三向各长 \(b_i\) 步的柱上。**时间上允许整圈。** 取偶数 \(p_i\ge2,\ p_i b_i\le n_i\)，记
\[
       \delta_i=p_i^{-1}+\epsilon,\qquad
       \delta=\max_{i=1,2,3}\delta_i .
\]
可将 \(b_i\) 增大到正整数以容纳所有取向的边。所用事件 \(\mathcal E\) 对带符号轴变换不变。对一组有序交换三元 \(\mathbf h\in F^3\)，令
\[
    W([\mathbf h];Y)=\mu(Y\mathbf1_{\mathcal E}
                                \mathbf1_{\alpha=[\mathbf h]}),
       \qquad
    \mathcal U(\mathbf h;Y)=|C_F(\mathbf h)|\, W([\mathbf h];Y).
\]
这里 \(\alpha\) 是修补后的空间同时共轭类，\(C_F(\mathbf h)\) 是同时中心化子。特别 \(\mathcal U(\mathbf 1;Y)= f W([\mathbf1];Y)\)。

对 \(s\in A^3\)，在 \(\alpha=1\) 时用 [CUT §3](CUT.md) 的时间复制格定义
\[
 R_s(Y)=f^{-1}\,\mu\!\left(Y\mathbf1_{\mathcal E}
          \mathbf1_{\alpha=1}
            \#\{\kappa:m(\kappa)=s\}\right).
\]
于是
\[
      \sum_s R_s(Y)=W([\mathbf1];Y),\qquad
      R_0(Y)=\mu(Y\mathbf1_{\mathcal E}\mathbf1_{B}).               \tag{T8}
\]
后一项可取任何一张空间片的 \(B\)。时间复制的作用是允许原来的有限商时间绕圈不平凡。若直接对原四绕圈全固定，估计会消耗时间支架，不能用于后面的多次重复。

## 3　逐空间轴去掉有限分支

固定一个空间轴 \(i\)，另两空间轴绕圈为一对 \(\mathbf a\)，记 \(D_i=C_F(\mathbf a)\)。对 \(D_i\) 中任一不可约酉表示 \(\rho\)，维数 \(d_\rho\)，由 [SLAB §1](SLAB.md) 的传输步骤和 (T6)，
\[
    \Re \Psi_\rho(Y)\ge -d_\rho\delta_i,\qquad
    \Psi_\rho(Y)=\sum_{[h]\subset D_i}
           \chi_\rho(h) W([h,\mathbf a];Y).                        \tag{T9}
\]
按 \(D_i\) 的共轭类求和。这里先给实际原积分插入 \(Y\)，未用另一个热圆或重新选定的裸耦合。

在要比较 \(\mu(Y\mathbf1_{\mathcal E})\) 和 \(W([\mathbf1];Y)\) 时，可把 \(Y\) 替换为它在三个空间反射下的平均。每个反射绕自身支架区间的中点作，整数或半整数中点都保持格。这样 \(b_i\) 不增加，两目标积分都不变。此时 (T9) 中 \(\Psi_\rho(Y)\) 为实数，因为反射 \(i\) 只把 \(h\) 换成 \(h^{-1}\)。由有限群角色列正交，
\[
 \mathcal U(h,\mathbf a;Y)=\sum_\rho\overline{\chi_\rho(h)}\,\Psi_\rho(Y).
\]
比较 \(h=1\) 与一般 \(h\)，各系数 \(d_\rho-\Re\chi_\rho(h)\) 非负，且 \(\sum_\rho d_\rho(d_\rho-\Re\chi_\rho(h))\le |D_i|\)，后式即正则表示的角色。故
\[
        \mathcal U(h,\mathbf a;Y)
             \le \mathcal U(1,\mathbf a;Y)+ f\delta_i.
\]
在空间三轴逐个用，按轨道大小将 \(\mathcal U\) 求和，得到
\[
       \mu(Y\mathbf1_{\mathcal E})
          = f^{-1}\sum_{\mathbf h\in\operatorname{Hom}(\mathbb Z^3,F)}
                                     \mathcal U(\mathbf h;Y)
          \le M_F \,W([\mathbf1];Y)+3M_F\delta .                  \tag{T10}
\]
对 \(F=1\) 去掉误差项，直接取等号。这里 \(M_F\) 是一个可靠的上端，未假定同时共轭类等权。

## 4　三个提升周期

改按第一空间轴演化，取 \(m_{12},m_{13}\) 的任意两个字符，其他电字符取平凡。对静态的 \(m_{23}\) 不加限制。由 [SLAB §2](SLAB.md)，
\[
 \Re\sum_s\chi(m_{12})\eta(m_{13}) R_s(Y)\ge-\delta_1 .
\]
其中 \(m_{13}=-m_{31}\)，标架按 \(s\) 的对应分量求值。对全部字符求和，分出平凡的一项，得
\[
       \sum_s R_s(Y)\ \le\
         k^2\sum_{v\in A}R_{(v,0,0)}(Y)+(k^2-1)\delta_1 .
\]
再按第二空间轴演化，固定静态 \(m_{31}=0\)，把 \(m_{21}\) 的全部字符作**平均**，因而要求 \(m_{12}=0\)。对 \(m_{23}\) 的任一字符 \(\psi\) 有
\[
     \Re\sum_v\psi(v) R_{(v,0,0)}(Y)\ge-\delta_2.
\]
于是 \(\sum_v R_{(v,0,0)}\le k R_0+(k-1)\delta_2\)。合并得
\[
            W([\mathbf1];Y)\le k^3 R_0(Y)+(k^3-1)\delta .          \tag{T11}
\]
不必假设三个方向每种联合字符都来自同一根演化轴。若 \(k=1\)，此节就是 (T8)。

## 5　只按空间宽度收费的上端

由 (T8)–(T11) 及 (T2)，对于原来的 \(Y\) 有
\[
 \boxed{\quad
    \mu(Y)\le M_F k^3\,\mu(\mathbf1_B Y)+
       \epsilon+M_F\big[3\mathbf1_{f>1}+k^3-1\big]\delta .
                    \quad}                                       \tag{T12}
\]
取 \(\mathbf1_B\) 在任意预定的一片。\(Y\) 可随 \(N,R\) 变化，无需连续或规变不变。若只在前两空间轴有短支架且 \(F=1\)，由第 4 节只需这两轴的 \(\delta_i\)。所有轴都只用实际的整数格步。固定空间物理宽度时，可取 \(p_i\) 为允许的最大偶数，得 \(O_G(1/R)+O_G(\epsilon)\) 误差。支架可以含任意多份时间平移，即使它们共用底场。这里不能把 \(Y\) 换成有符号反射乘积，见[如何保留其符号](PAIR.md)。
