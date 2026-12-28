# 从非负事件到带符号的局域反射配对

本页给出全程使用同一普通转移的有限格不等式。投影只在空间片上作。[CUT (T1)–(T5)](CUT.md) 的 \(T,\Pi,P,E_{\rm el},Z,\mu\) 固定。以下记时间步数为 \(n=n_0\)。

## 1　三种配对

设 \(V\) 是正时间宽 \(w\ge1\) 步的一份复读数，支撑严格在 \(0<t<w\) 内。三根空间轴的读取宽度分别至多 \(b_i\) 格步，三条空间中心截口取在支架外。此处可把 \(w,b_i\) 各增大两步留空白。用 \(J\) 表示时间几何反射，置
\[
                        X=\Re[(\overline{JV})V].
\]
实际局域点场及其有限和均可在充分大的原方体这样放置。

记 \(B_V\) 为 \(w\) 步真核插入 \(V\) 后的算子，列坐标为初片，行坐标为末片。它与每个 \(U_z\) 对易，因为沿整段在同一空间截口作变换，所有面价不变且 \(V\) 避开截口。定义
\[
 \begin{split}
   Q(V)&=\mu(X)=Z^{-1}\|T^{n/2-w}B_V\|_{\rm HS}^2,\\
   Q_{\rm cut}(V)&=Z^{-1}\|\Pi T^{n/2-w} B_V\|_{\rm HS}^2,\\
   K&=\Pi T\Pi=P T P E_{\rm el},\\
   \nu(Y)&=|\mathcal C|^{-3}\sum_z
                 \mu_z\!\left(Y\prod_{s=0}^{n-1}\mathbf1_{B^+}(U_s)\right),
     \qquad Q_\circ(V)=\nu(X).
 \end{split}                                                     \tag{T16}
\]
\(K\) 是普通核的正压缩，同时保持函数逐点非负。用每张片都要求 \(P\) 的真段核，再在两端投影电中性，得 \(B_V^\circ\)。在支架避开空间截口的读数上，所有电平均都能通过插入，合为一份。于是
\[
   \nu(1)=\operatorname{Tr}K^n/Z\le1,\qquad
   Q_\circ(V)=Z^{-1}\|K^{n/2-w}B_V^\circ\|_{\rm HS}^2\ge0 .
\]
这说明 \(\nu\) 在这些读数上保持时间平移，穿过时间闭合处时只需把相应一段作同一平坦中心变换。式中 \(\mu_z\) 的分母始终为 \(Z\)，\(\nu\) 不另归一。

始终有**精确上端**
\[
                  0\le Q_{\rm cut}(V)\le Q(V).                   \tag{T17}
\]
这里允许 \(V\) 的逐格幅度发散。对于 \(\|V\|_\infty\le1\)，另有
\[
                   |Q_\circ(V)-Q_{\rm cut}(V)|\le\epsilon .       \tag{T18}
\]
因为后一种只在对径切片要求 \(P\)，其余是同一电闭合积分。[CUT §4](CUT.md) 保证两指标在各闭合的好事件上一致。仅对有幅界的读数用 (T18)。这一限制会在[点场极限](SPECTRAL.md)中处理。

## 2　非负事件的支配

对同一支架空间柱的任意 \(0\le Y\le1\)，只要求它不读空间中心截口，时间上可以用全部圆。在普通全场作任一固定平坦中心变换，\(Y\) 不变，故 (T4) 的不交并给
\[
            \mu(P Y)=q_c^3\mu(\mathbf1_B Y),
\]
这里 \(P,\mathbf1_B\) 在同一预定片上读取。好时 \(P\) 贯穿全部片，另因 \(\nu\) 含普通闭合项，
\[
            \mu(PY)\le|\mathcal C|^3\nu(Y)+\epsilon.
\]
由 [TANGENT (T12)](TANGENT.md)，
\[
 \begin{split}
        \mu(Y)&\le D\,\nu(Y)+\mathfrak e,\\
        \mathfrak e&=(1+M_F k^3/q_c^3)\epsilon
              +M_F\big[3\mathbf1_{f>1}+k^3-1\big]\delta .
 \end{split}                                                     \tag{T19}
\]
若 \(F=A=1\)，则 \(\mathfrak e=0,\ D=|\mathcal C|^3\)，这一步只用普通项在电平均中出现。整个推论不需要磁扭曲的配分下端。\(Y\) 可依赖同一底场上的任意多份时间平移，取正部也行。

## 3　奇数个反射对

取 \(|V|\le1\)。用 \(m\) 个互不重叠、依次平移的 \(2w\) 步区间，各放一份 \(X\)，余下 \(r=n-2wm\) 步留空。要求 \(m\ge1\) 为**奇数**，无需整除。记这些读数为 \(X_j\)，均值为 \(\bar X\)。则
\[
     \boxed{\quad
        \nu(\bar X\le-u)\le e^{-m u^2/4}\,\nu(1)
                    \quad(0\le u\le1),\qquad
        \nu((-\bar X)_+)\le\sqrt{\pi/m}\,\nu(1).
                   \quad}                                        \tag{T20}
\]
没有独立性前提。证明用原反射，把一份实部乘积的段核写成
\[
  L=B^\circ_{\Re V}(B^\circ_{\Re V})^*
         + B^\circ_{\Im V}(B^\circ_{\Im V})^*\succeq0 .
\]
故对 \(0\le v\le1\)，
\[
    \nu\left(\prod_{j=1}^{m}(1-vX_j)\right)
        =Z^{-1}\operatorname{Tr}\big[K^r(K^{2w}-vL)^m\big]
        \le Z^{-1}\operatorname{Tr}K^n=\nu(1).
\]
特别说明不等式。\(Y_0=K^{2w}-vL\) 自伴，可能有负谱。奇次幂使负部分在与 \(K^r\) 取迹时只给非正项。正部的递降特征值逐个不超过 \(K^{2w}\) 的相应特征值。按正迹重排上端
\[
   \operatorname{Tr}K^r (Y_0)_+^m
       \le\sum_j\lambda_j(K)^r\lambda_j((Y_0)_+)^m
       \le\operatorname{Tr}K^n.
\]
首步可将正部按前若干特征向量的投影逐差展开，秩 \(j\) 投影在 \(K^r\) 上的迹不超过前 \(j\) 个特征值之和。\(r=0\) 直接求和。这里没有对一般不对易的算子幂作有序比较。

用 \(\log(1-vx)\ge-vx-v^2\) 对 \(|x|\le1,\ 0\le v\le1/2\) 成立。取 \(v=u/2\)，在所求事件上乘积至少为 \(e^{m u^2/4}\)。被积函数在全场非负，故有概率界，积分即得第二式。

## 4　局域下端

在 (T19) 中取 \(Y=(\bar X)_+\)，两种律的时间平移不变性和 (T20) 给
\[
 \boxed{\quad
   Q(V)\le D\,Q_\circ(V)+D\,\nu(1)\sqrt{\pi/m}+\mathfrak e
     \le D\,Q_{\rm cut}(V)+D\sqrt{\pi/m}+\mathfrak e+D\epsilon .
                     \quad}                                      \tag{T21}
\]
若 \(\|V\|_\infty\le H_0\)，右边两式的加性误差乘 \(H_0^2\)，各配对仍使用原 \(V\)。若 \(V\) 的时间半宽和空间宽度分别为物理 \(w_0,l_i\)，可取允许的最大奇数 \(m\) 与最大偶数 \(p_i\)。在原物理方体中，固定 \(w_0,l_i\) 时加性误差对单位幅度至多
\[
               O_G\big(\sqrt{(w_0+a)/R}+
                        \max_i(l_i+a)/R+\epsilon\big).
\]
同式允许这些宽度随 \(R\) 变化，先细化再扩盒时只需各宽度为 \(o(R)\) 才能令误差消失。取 \(V=1\) 直接用 (T19)，可得 \(\nu(1)\ge(1-\mathfrak e)/D\)。

在基本 \(SU(2)\) 取全中心，\(K=T E_{\rm el}\)，\(Q_\circ=Q_{\rm cut}\)，任意 \(\beta\ge0\) 时逐格成立
\[
       Q_\circ(V)\le Q(V)\le
            8 Q_\circ(V)+8\,\nu(1)\sqrt{\pi/m}
                \qquad(\|V\|_\infty\le1).                         \tag{T22}
\]
这里 \(Q(V)\) 包含全部八个电荷的底态和激发，\(Q_\circ\) 只留电中性。单独一个非中性态相对普通真空的能差可以很小。结论关乎同一局域插入给出的跃迁权，未比较两张绝对能量表。
