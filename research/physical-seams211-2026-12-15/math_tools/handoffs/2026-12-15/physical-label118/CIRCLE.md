# 同一普通圆的多片总相关与可读标签

## 1　一个逐构形上端

在有限原 Wilson 圆取同一空间盒、同一正裸耦合与完整 Gauss 投影。\(T_s(x,y)\) 为正自伴转移的核，时间 \(s\) 取格步的正整倍数，按普通首根归零。记 \(K(s)=\operatorname{Tr}T_s\)，
\[
 H_s(x)=T_s(x,x),\qquad \pi_s(x)=H_s(x)/K(s).
\]
\(H_s\) 为算子核在对角线的取值。若需要在一般可测空间上表述，直接取
\(H_s(x)=\int T_{s/2}(x,v)^2\,dv\)，半幂可按谱演算，不要求其逐点非负。有限原格也可只用偶数步。

依次取 \(k\ge2\) 张完整空间片，正间隔 \(s_i\)，总长 \(S=\sum_i s_i\)，循环下标 \(x_{k+1}=x_1\)。联合密度和单端分别是
\[
    P(\mathbf x)=K(S)^{-1}\prod_i T_{s_i}(x_i,x_{i+1}),\qquad
    P_i=\pi_S.
\]
总相关量 \(\mathcal I(P)=D(P\Vert\prod_i P_i)\)。有精确分解
\[
 \boxed{\begin{aligned}
   \sum_i\log K(s_i)-\log K(S)
     &=\mathcal I(P)+\sum_i D(\pi_S\Vert\pi_{s_i})
                         +\sum_i E_P[-\log R_{s_i}(X_i,X_{i+1})],\\
   R_s(x,y)&=T_s(x,y)/\sqrt{H_s(x)H_s(y)}\in[0,1].
 \end{aligned}}                                                  \tag{C1}
\]
右侧逐项非负。事实上 \(R_s\) 是两个半程核向量归一后的内积，把它代回 \(P\) 就得 C1。零密度按支撑限制。也可先对每个端取参考密度
\(\sqrt{\pi_{s_{i-1}}\pi_{s_i}}\)，它的总质量至多一，故左侧对总相关量的上端不需要边缘密度的对数可积性。公式只涉及核比，按时间同乘任意 \(\exp(as)\) 不变。

左端也有另一种读法。设每段各自为一只普通圆，给定起点 \(x\) 后在中点取条件密度 \(T_{s/2}(x,\cdot)^2/H_s(x)\)。如果半程是真正的非负核，则 \(R_s(x,y)\) 就是两种起点下这两份中点律的亲和度。期望使用的是**完整 \(S\) 圆**上的相邻实际片。它绝非逐点下端，也不在一张短段圆上平均。

## 2　原谱、截断投影和取限

固定 [#107 (3)–(4)](../../2026-12-14/physical-mark107/README.md) 的同一实表及上游输入，\(u_n=2^nu_0\)，空间形状在固定正紧盒内，\(s\) 以 \(u_n\) 为单位。仍先固定有限物理前缀，按原提取先加细再扩外盒，最后在所得表上取层列。置
\[
 \lambda_{ni}=a_n(S_{\rm sp})-w_{ni},\quad
     Z_n(s)=\sum_i e^{s\lambda_{ni}},\quad
 h_n=K_n(1;S_*)\left(K_n(1;S_*)/K_n(32;S_*)\right)^{1/31},
 \qquad S_*=(4,8,32).
\]
本页假设 \(\sup X_n J_n<\infty\)，研究任一条 \(h=h_n\to\infty\) 的列。对数 \(L=\log h\)。有 \(h=O(n+1)\) 且 \(h=X_n+O(1)\)。在所用空间形状上，写 \(a=a_n(S_{\rm sp})\)，省略层号。则 \(a=O(1)\)，
\[
 \begin{split}
 |Z(s)-h|+\sum_i\lambda_i^2 e^{s\lambda_i}&\le C_I
                     &&(s\text{ 属于正紧段 } I),\\
 |Z(s)-h|&\le C\exp(C s^{-3})&& (2^{-n}\le s\le1).               \tag{C2}
 \end{split}
\]
以上只需项目中的物理谱输入，下面对核的推理全部可以在有限格上先做。为此把所有实际时间单位圆的原指数换成
\[
 \lambda_i^\circ=c-w_i,\qquad c=\log[K(1)/K(2)]=a+O(1/h).
\]
对固定层，\(c\) 不依赖任何未知的真空能减法。换指数使 \(Z(s)\) 乘 \(1+O_I(1/h)\)，保留 C2 的界和短时误差。以下仍以 \(\lambda\) 表示经这一次共同平移后的指数，以 \(c\) 表示最大值。有限格 \(\lambda=-\infty\) 的零核部分直接略去。取
\[
 P=\mathbf1_{\{\lambda\ge -1\}},\qquad m=\operatorname{rank}P .
\]
门槛也可在 \([-2,-1]\) 内任意移动，不要碰到要取限的热根。由时间一的割线和二阶差，
\[
   m=h+O(1),\quad
   \sum_{i\in P}\lambda_i=O(1),\qquad
   \sum_{i\in P}\lambda_i^2=O(1).                                \tag{C3}
\]
首式在低端对 \(e^\lambda(1-\lambda)\) 用 Taylor，在高端用
\((1+|\lambda|)e^\lambda\le 2\lambda^2e^\lambda\)。第二式对时间导数作同一分拆。记 \(W_s=e^{cs}T_s\)，则
\[
 \|W_s-P\|_{\rm HS}^2\le C e^{C s^{-3}}
                 \quad(L^{-1/3}\le s\le C_0).                    \tag{C4}
\]
在 \(P\) 内用 C3。在外面以 C2 的二阶中心差估计
\(\sum_{\lambda<-1} e^{2s\lambda}\le C s^{-2} [Z(s)+Z(3s)-2Z(2s)]\)。
短时下端也可改成任意固定正常数乘 \(L^{-1/3}\)。因 \(h=O(n+1)\)，它所用的最短时间已超过 \(2^{-n}\)。

**限序。** C2–C4 在证明中只用有限个物理时间值及围绕它们的固定割线。对每个固定 \(n\) 先选实际整步、偶步，使各间隔及所需的分点趋于这些时间，可把 \(S\) 固定后调整最后一段。在充分晚的外盒及其充分细格上，上述上端增加常数即可。也可用正时间凸性由有限外扩网格同时控制整个短时区间。所选投影、标签和实际概率可随原格改变。本页给的是关于有限原格的存在性及有界读数的前后限，不假定有一个逐点定义的连续极限场或连续极限转移核。

## 3　一个原短时正核强制同一套公共标签

可再把 C3 的 \(P\) 限于三向全部整数动量标记为零的子空间，以下就作此选择。实际格上取空间平移不变子空间，先作平移平均再按谱截断。由 #107 (3)、[有限窗消混叠](../../2026-12-13/physical-shift87/ALIAS.md)、[原步读数 §3](../../2026-12-13/physical-shift87/READOUT.md) 和[联合标记的接续](../../2026-12-13/physical-seed89/PLANES.md)，在所取的有界能窗内删去的秩是 \(O(1)\)。C3–C4 仍然成立，仍用 \(m\) 表示余秩。这里的 \(m\) 不是三维动量。投影的每个像向量同时在 Gauss 子空间内。

记 \(l(x)=P(x,x)\)，\(\theta_{xy}=P(x,y)/\sqrt{l(x)l(y)}\)，零行任取方向。定义
\[
  \mathcal T=\iint |P(x,y)|^2(1-\theta_{xy})\,dx\,dy .
\]
任给固定 \(0<\epsilon<1/2\)，
\[
   \boxed{\mathcal T\le C_\epsilon[h^\epsilon+c h/L^{4/3}].}      \tag{C5}
\]
下面给出原时长的选择和正性输入。取 \(D=\delta L^{4/3}\)。在 \(P^\perp\) 中 \(\lambda>-D\) 的根最多有
\[
 O(1)+ C e^{vD}v^{-2}\exp(C v^{-3}),\qquad v=B L^{-1/3}.
\]
这是对 \(\lambda<-1\) 用 C2 的中心差。先取 \(B\) 足够大，再取 \(\delta\) 足够小，右端为 \(O_\epsilon(h^\epsilon)\)。二者固定，均不依赖细格或层。选真实原格步长的正整数倍 \(q\in[1/D,2/D]\)。只需这一处 \(T_q(x,y)\ge0\)，它是同一原作用的核，含全部空间键与时间键的 Gauss 平均。不能把一个不同世界里的同谱正矩阵当作此核。

在 \(P\) 像上抽标准实高斯 \(f\)。由逐元非负性，
\[
 E\langle |f|,(1-T_q)|f|\rangle
 \le E\langle f,(1-T_q)f\rangle\le q(mc+O(1)).
\]
用 [R14](../physical-rate118/README.md) 的中心化绝对值证明。在 \(P^\perp\) 上，\(|f|\) 的协方差迹至少
\((1-2/\pi)\mathcal T/2\)，中间根每个至多付 \(1-2/\pi\)，其余的 \(1-T_q\) 至少为 \(1-e^{-1}\)。这就给 C5。有限格 Haar 空间上协方差核仍是有限高斯列给出的正迹类，证明中的行和用 \(l(x)\,dx\) 积分即可。实际只要求沿所取层列可选择上述一个正短时核。

取每点的行误差 \(d(x)=\int l(y)\theta_{xy}^2(1-\theta_{xy})\,dy\)。按 [R6](../physical-rate118/README.md) 把 \(d\le1/2048\) 的非零行分组。同组内积至少 \(7/8\)，异组绝对值至多 \(1/4\)。各组代表的 \(31/32\) 邻域互不交，每个在 \(l(x)dx\) 下有质量至少 \(63/64\)，故可测组数有限。各组质量 \(q_j\) 满足 \(\sum q_j|1-q_j|\le C\mathcal T\)，坏行总质量 \(O(\mathcal T)\)。合并小组并重配 \(O(\mathcal T)\) 质量即可取恰好 \(m\) 组，每组 \(l\) 质量一。具体可先去掉质量小于 \(1/2\) 的组，余组数为 \(m+O(\mathcal T)\)，再截断过大组、补足缺额。
 
分配可在规范及平移商下完成。原 SU(2) 空间片上空间基本面半迹之和是非恒实解析函数，其水平集为 Haar 零集。以它为分位数即可在任何剩余不变集合上切出给定 \(l\) 质量。一般群不必使用此加强，保留 \(O(\mathcal T)\) 的总质量差也可。所得单片函数记为 \(\mathfrak a(x)\)。对同一标签表有
\[
   \int_{\mathfrak a(x)\ne\mathfrak a(y)} |P(x,y)|^2dxdy
                \le C\mathcal T .                              \tag{C6}
\]

## 4　单一标签耗尽多片总相关

令 \(S\) 在固定正紧区间内，所有 \(s_i\ge B_\epsilon L^{-1/3}\)，这里 \(B_\epsilon\) 足够大，使 C4 中的平方误差至多 \(C_\epsilon h^\epsilon\)。可同时选择多只这种圆，用同一空间、同一格距和同一套片标签。在一只圆上写 \(A_i=\mathfrak a(X_i)\)，则
\[
 \begin{split}
 \max_{i\ne j}\Pr\{A_i\ne A_j\}
   &\le C_\epsilon(cL^{-4/3}+h^{-1+\epsilon})=:\xi,\\
 \|\mathcal L(A_i)-U_m\|_{\rm TV}&\le C h^{-1/2}.
 \end{split}                                                     \tag{C7}
\]
第一行在错配集上对 \(W_s(x,y)W_{S-s}(x,y)\) 用 Cauchy，其中 \(s\) 为两片的实际圆距。两个平方积分各由 C4、C6 支付，再除 \(Z(S)=h+O(1)\)。第二行对 \(W_S(x,x)-l(x)\) 作迹范数比较，C3 给窗内 \(O(\sqrt h)\)，窗外固定正时的热尾及被删动量共 \(O(1)\)。单片标签还满足 \(\max_j\Pr(A_i=j)=O(1/h)\)，因为窗内 \(W_S\le C P\)，窗外总热权有界。

用 \(h_2\) 表示自然对数的二元熵。对 \(A=A_1\)，有
\[
 \begin{split}
 0\le \log m-H(A)&\le O(h^{-1/2}L),\\
 H(A\mid X_i)&\le h_2(\xi)+\xi\log(m-1)\quad(i>1),\\
 \mathcal I(P)&=\sum_{i=2}^k I(A:X_i)
       + E_A D\left(P_{\mathbf X\mid A}\,\middle\|\,
                                     \prod_i P_{X_i\mid A}\right).
 \end{split}                                                     \tag{C8}
\]
末行只用 \(A\) 是 \(X_1\) 的函数，连续片可先作 KL 链式分解。将 C8 代回 C1，因 \(\log Z(s_i)=\log h+O_\epsilon(h^{-1+\epsilon})\)，得到
\[
 \boxed{\begin{split}
 &E_A D\left(P_{\mathbf X\mid A}\,\middle\|\,
                          \prod_i P_{X_i\mid A}\right)
  +\sum_i D(\pi_S\Vert\pi_{s_i})+
       \sum_i E[-\log R_{s_i}(X_i,X_{i+1})]\\
 &\qquad \le C_\epsilon k
  [h^{-1/2}L+h_2(\xi)+\xi L+h^{-1+\epsilon}]
             =O_\epsilon(kL^{-1/3}).
 \end{split}}                                                    \tag{C9}
\]
对固定片数，给定第一片的一个标签后，**所有完整原片**的条件总相关趋零。对 \(k=o(L^{1/3})\) 仍然成立。留 \(k\asymp L^{1/3}\) 片则只得到每间隔的误差趋零。这个结论比每个标签所占的热权接近 \(1/h\) 多用了真实短时正性与全部中间热尾。

还可统一各个分量的条件律。令 \(\mu_j(dx)=\mathbf1_{\mathfrak a(x)=j}l(x)\,dx\)，则
\[
 \left\|P-\frac1m\sum_{j=1}^m\mu_j^{\otimes k}\right\|_{\rm TV}
 \le \sqrt{\tfrac12 E_A D(P_{\mathbf X\mid A}\Vert
                 \prod_i P_{X_i\mid A})}+O(k(\xi+h^{-1/2})).     \tag{C10}
\]
先作条件 Pinsker，再逐个将 \((A,X_i)\) 换成 \((A_i,X_i)\)，付错配概率。用 C7 证明中的**原片**迹范数界，把 \((A_i,X_i)\) 换成 \(m^{-1}\mu_j\)。若在乘积里先保持原混合权，平均条件 TV 至多为联合 TV 的两倍。最后改混合权一次。C10 本身不把 TV 推回 KL。

这些结论只在高秩分支强制逐格存在一套同圆标签。标签的构造允许随层、格距与空间形状变动。既没有给定某个支撑相后仍有大熵的结论，也没有把不同时长出现的一维共同标签当成真实超选扇区。
