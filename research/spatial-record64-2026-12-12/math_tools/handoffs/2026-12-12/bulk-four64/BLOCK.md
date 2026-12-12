# 在正密度的盒族上检验一份新 Wilson 场

本页只讨论拟拿来替换真实中间层的另一份候选分布 \(\mathsf Q_\gamma\)，即周期 \(n\) 的四维 Wilson 场，裸耦合 \(\gamma>0\)。\(n=n_r\) 沿 [DENSITY](DENSITY.md) 的同一 Run，因原周期为四的倍数、所有 \(L_i\) 为奇数，\(n\) 为偶数。这里
\[
             n\to\infty,\qquad\gamma\to\infty,\qquad
                              \gamma\le C_0\log n .
\]
不要求 \(\gamma/\log n\) 有正下端。归一实 Lie 维数 \(g=\dim G>0\)。对一条固定长、不重边的单面或相邻两个共面的 \(2\times1\) 矩形边界 \(C\)，有向边流记为 \(c\)，令
\[
    v_C=\langle c,K_\infty c\rangle,\qquad
    Z_\gamma(C)=
         (e^{-\gamma |I-U_C|^2},e^{-2\gamma |I-U_C|^2}),\qquad
    z_C=\big((1+2\tau v_C)^{-g/2}\big)_{\tau=1,2}.
\]
\(K_\infty\) 在此用单色横向核。内积是无权计数，每个正向面只计一次。两种读数都只读根共轭轨道。

## 1　结论和几何

任给 \(\delta>0\)，可选一个**固定**奇数 \(s\) 充分大，放置 \(N\ge c_s n^4\) 个内边长 \(s\) 的不交四维立方盒，在各自中心放一份 \(C_j\) 的平移。给定全部不触碰任何内点的原边，其信息记为 \(\mathcal E\)。各盒活动边是至少一端在盒内的边，给定 \(\mathcal E\) 时，盒内场按各自真实 Wilson 条件律独立。存在 \(c_\delta>0\)，使充分大 \(n\) 时
\[
 \boxed{\quad
 \Pr_{\mathsf Q_\gamma}
   \left\{\#\{j: |E_{\mathsf Q_\gamma}(Z_\gamma(C_j)\mid \mathcal E)
                                 -z_C|>\delta\}>\delta N\right\}
                       \le e^{-c_\delta n^4}.
 \quad}                                                          \tag{496}
\]
常数可依 \(C_0,G,\delta\)。所有 \(s\) 固定后才取 \(n,\gamma\) 大。可以在每轴的 \([2,n-3]\) 中按间隔 \(s+4\) 放置从零到 \(s+1\) 的闭盒，保留整个一层壳，避免所有方向跨越同一周期切口。没有一个面包含两个盒的活动边，条件乘积由原作用局部性直接得到。所有闭盒均不交。

## 2　许多轴树同时失效的上端

写 \(D_j^+\) 为各闭盒。按固定坐标序从下角沿轴树到每点，逐边令树规内的链接为相应的闭路积。把最后一步沿后于其轴的各段逆序移回，所得链接距一至多三份宽一、长至多 \(s+1\) 的矩形弦长之和，见 [RECT §2](../variance62/RECT.md)。每个确定盒只用至多 \(C s^4\) 个这样的矩形。令
\[
        h_s=B\sqrt{s\log s},\qquad
    \mathcal G_j=\{\text{所有这些矩形弦长}\le h_s/\sqrt\gamma\}.
\]
这里 \(B\) 是充分大的固定常数。于是 \(\mathcal G_j\) 上整盒有逐边弦距至多 \(3h_s/\sqrt\gamma\) 的共同框架。对任一固定小 \(d>0\)，当 \(s\) 充分大时，
\[
         \mathsf Q_\gamma\{\#\{j:\mathcal G_j^c\}\ge d N\}
                                      \le e^{-c_{d,s} n^4}.        \tag{497}
\]
证明中所有矩形都在同一份真实原场上。若有 \(dN\) 个坏盒，则其中至少 \(dN/4\) 个盒各有一个坏矩形的长边沿同一时间轴。将时间规定在统一切口，取 \(k=n-1\) 个开步，用同一列的实际时间积将每一片运到起片。此时每个宽一的矩形弦长恰为一根横向正边在其两端时间片的向量差的模。若矩形另取反向或另一基点，弦长相同。

选 \(m=\lceil dN/4\rceil\) 个这样的盒，指定每盒一个矩形。在每个矩形择环境空间正交坐标及符号，使相应的有向差至少为 \(c_G h_s/\sqrt\gamma\)。这只是有限个事件的并。固定这些选择后，把每份有向差沿其横向边的时间列写成逐步差分和，取共同的正实系数 \(l\) 乘上。由于闭盒不交，各份差分的「时间步、横向边」对不重合。故 [LINEAR (2)](../strip-tilt59/LINEAR.md) 的整片倾斜平方和至多 \(m(s+1)l^2\)。其未投影迹比 (1) 在本页范围仍为 \(1+o(1)\)，直接代入
\(C n^3(1+\gamma)^C e^{-c n/(1+\gamma)}=o(1)\) 即可。该迹比估计只使用私有时间键卷积和上式，未用 \(\gamma\) 的对数下端。取指数 Markov 并优化 \(l\)，所有指定差均大的概率至多
\[
                         2\exp(-c_G m B^2\log s).
\]
长轴选择四种，选盒至多 \((eN/m)^m\)，每盒矩形、环境坐标和符号至多 \(C_G s^4\) 种。先固定充分大的 \(B\)，再依 \(d\) 取 \(s\) 大，将其合并便得到 (497)。全程只在联合指数矩中使用一次未投影迹比。

现在令 \(q_j(\mathcal E)=\Pr(\mathcal G_j^c\mid\mathcal E)\)。任给 \(0<\eta<1\)，若超过 \(\delta N\) 个盒有 \(q_j>\eta\)，则给定 \(\mathcal E\) 后坏盒数的期望至少为 \(\delta\eta N\)。坏盒总数至多 \(N\)，故这种环境下至少 \(\delta\eta N/2\) 个坏盒的条件概率至少为 \(\delta\eta/2\)。用 (497) 在 \(d=\delta\eta/2\) 上积分得
\[
  \Pr_{\mathsf Q_\gamma}\{\#\{j:q_j(\mathcal E)>\eta\}>\delta N\}
                    \le (2/(\delta\eta))\,e^{-c_{d,s} n^4}.        \tag{498}
\]
这一步不需要独立性。

## 3　好的条件环境中小环的均值

设 \(q_j\le\eta\)，\(\eta<1/20\)。该壳有一份可使全部壳边距一至多 \(4h_s/\sqrt\gamma\) 的框架，因为 \(\mathcal G_j\) 有条件正概率。只用壳原变量按确定的可测规则选一份。按 [DIRICHLET (260)–(261)](../bulk-loop61/DIRICHLET.md)，在 \(\mathcal G_j\) 上相应内点规范使 \(A\in\mathcal H=\ker d_0^*\)，并有
\[
             \sqrt\gamma\|A\|_\infty\le b_s=C h_s\log(2+s).
\]
常数 \(C\) 统一，\(s\) 固定后 \(\gamma\) 足够大。取更宽的整切片 \(\sqrt\gamma\|A\|_\infty<B_s\)，半径常数 \(B_s>b_s\) 允许依 \(s,\eta\) 先取任意大，再取 \(\gamma\) 大以满足该页的反演、小角及唯一性条件。该开切片至少有 \(1-\eta\) 的真实条件质量。

在整切片上取 \(X=\sqrt\gamma A\)，壳对数按相同倍率放大，记其固定面贡献为 \(D_{\rm out}\)。由 Wilson 价格二阶 Taylor 和精确换元，给定环境后将真实律限制到该切片并归一，其对数密度除去常数为
\[
         -\tfrac12\|dX+D_{\rm out}\|_2^2+o_{\gamma\to\infty}(1)
\]
于整个截断域一致成立。确实只有固定 \(O(s^4)\) 个面，三次余项为
\(O_s((B_s+h_s)^3/\sqrt\gamma)\)，换元对数变化由 (262) 为 \(O_s(B_s^2/\gamma)\)。内部顶点 Haar 不影响环的弦长。未截断的相应高斯 \(\mathcal N(m,K_s\otimes I_g)\) 定义在 \(\mathcal H\)，\(m\) 为上述最小二乘解，\(K_s\) 为 (393) 的有限盒横向逆。由 (258) 和最小性，\(\|m\|_\infty\le C_s h_s\)，常数可能依 \(s\)，在所有这些环境上统一。故可先取 \(B_s\) 充分大，使高斯截断掉的质量至多 \(\eta\)。

\(\mathcal G_j\) 上的更小半径切片在真实律中质量至少 \(1-\eta\)。由刚才两次比较，未截断高斯在 \(\|X\|_\infty\le b_s\) 内的质量至少 \(1-2\eta-o_\gamma(1)>1/2\)。因此 \(\|m\|_\infty\le b_s\)。若有某个边向量的均值模超过 \(b_s\)，沿其方向的一维正态在该区间质量至多一半，即有矛盾。这里先取宽切片作统一比较，再从窄区的真实质量推回均值大小。

与 [TRACE (447)](../bulk-three63/TRACE.md) 一样，最小解 \(m\) 在内区满足 \(\Delta^2m=0\)，用 [MEAN (401)](../bulk-three63/MEAN.md) 得中心附近
\(\|\nabla m\|_\infty\le C b_s/s\)。对固定闭流 \(c\)，各方向系数和为零，故
\[
     |\langle c,m\rangle|
                 \le C b_s/s\le C B(\log s)^{3/2}/\sqrt s,\qquad
              \langle c,K_s c\rangle=v_C+O(s^{-2}).
\]
第二式由 [GREEN §2](GREEN.md) 中与 \(\beta\) 无关的中心核比较。固定 \(s,B_s\) 时，在整切片有
\(\sqrt\gamma(U_C-I)=\langle c,X\rangle+O_s(B_s^2/\sqrt\gamma)\)
于该代表中成立，弦长保持不变。若 \(Y\) 为均值 \(m_C\)、协方差 \(v I_g\) 的实正态，配方给
\[
       E e^{-\tau |Y|^2}=(1+2\tau v)^{-g/2}
                       \exp(-\tau |m_C|^2/(1+2\tau v)).
\]
两条有界测试的真实条件期望与 \(z_C\) 的距离因而至多
\(C\eta+C B^2(\log s)^3/s+o_\gamma(1)\)。先取 \(\eta\) 足够小，再取固定 \(s\) 足够大兼顾 (498)，最后增大 \(\gamma\)，使上式小于 \(\delta\)。用 (498) 即得 (496)。

## 4　两种小环按环长归一后的方差不同

置 \(\lambda_i=2-2\cos\theta_i,\ \lambda=\sum_{i=1}^4\lambda_i\)，频率按环面均匀取值。对 \(12\) 面和沿 \(1\) 方向相邻两面的边界，因闭流与梯度正交，其横向方差分别为
\[
 \boxed{\quad
        v_\square=E\frac{\lambda_1+\lambda_2}{\lambda}
                        =\tfrac12,\qquad
        v_{\rm rect}=E\frac{(4-\lambda_1)(\lambda_1+\lambda_2)}{\lambda}
                     =2 E\frac{\lambda_1\lambda_2}{\lambda}
                        \ge\tfrac45 .
 \quad}                                                          \tag{499}
\]
确实单面流的模平方为 \(\lambda_1+\lambda_2\)，两面流再乘
\(|1+e^{i\theta_1}|^2=4-\lambda_1\)。利用
\(E\lambda_1=E[(\lambda_1^2+3\lambda_1\lambda_2)/\lambda]=2\)
得第三个等号。由独立均匀的四个频率，
\(E\lambda_1\lambda_2=4\)，\(E(\lambda_1\lambda_2\lambda)=40\)，Cauchy 即得末项。故按环长相除，两个值分别为 \(1/8\) 与至少 \(2/15\)，严格不同。
