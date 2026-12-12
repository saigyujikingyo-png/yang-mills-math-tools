# 在三张真实圆上同时换一臂

使用 [FISHER](FISHER.md) 的原转移、空间截面和物理格距 \(\varepsilon\)。本页所有新核都只在正整数格步上作点态运算。令
\[
  b=t/2,\qquad c=R-b,\qquad
  0<\eta<t,\qquad 0<\delta\le\eta/4,\qquad
              J=J_R(t),\quad J_+=J_R(t-\eta).
\]
\(b,c,\delta\) 是整数格步的长度。\(J_+\) 的端点只作谱幂，可以不对齐。设 \(t-\eta\) 有足够的热迹余量。令
\[
 A=K_b/\sqrt{Z_{2b}},\quad B=K_c/\sqrt{Z_{2c}},\qquad
 w=(A+B)/2,\quad d=(A-B)/2,\quad
             r=d/w,\quad M=\|w\|_{\rm HS}^2 .
\]
\(r\) 是两张完整缝的实读数，\(|r|\le1\)，分别在两端规范不变。按
\(\pi(x,y)=w(x,y)^2/M\) 取期望。直接由 (417)
\[
 M=(1+e^{-J/2})/2\in[1/2,1],\qquad
   E_\pi r=0,\quad v:=E_\pi r^2=\tanh(J/4),\qquad
                         J=4\operatorname{artanh}v .              \tag{420}
\]

## 1　可实现的联合抽样

令两条臂的标签为 \(\sigma_1,\sigma_2\in\{+1,-1\}\)，符号 \(+\) 表长度 \(b\)，符号 \(-\) 表 \(c\)，相应的核记为 \(A_+=A,\ A_-=B\)。联合测度为
\[
           \frac1{4M}A_{\sigma_1}(x,y) A_{\sigma_2}(x,y)\,dx\,dy .
\]
给定标签，按两张缝的实际端点填入各臂的真实 Wilson 桥。给定标签的整圆恰为 \(2b,R,2c\) 三者之一，混合权分别由 \(1,e^{-J/2},e^{-J/2},1\) 归一化。给定缝 \((x,y)\) 后两臂连同标签条件独立，\(E[\sigma_i\mid x,y]=r(x,y)\)。特别 \(E\sigma_1\sigma_2=v\)。这一步来自转移核的精确分解，未假定相邻粗层或原场远处互相独立。

从 \(x\) 沿第一臂走 \(\delta\) 到 \(x'\)。令 \(m=-S'(R)\)，
\(C_\delta=e^{m\delta}K_\delta\)。令 \(w_\pm,d_\pm\) 是将 \(w,d\) 中两核的长度同时换成 \(b\pm\delta,c\pm\delta\)，保留原分母，再乘 \(e^{\pm m\delta}\)。有
\[
  C_\delta w_-=w,\quad C_\delta d_-=d,\quad
      C_\delta w=w_+,\qquad
  \Pr(dx\,dx'\,dy)=M^{-1}w(x,y)C_\delta(x,x')w_-(x',y)\,dx\,dx'\,dy.
\]
令 \(r_-=d_-/w_-\)，则 \(r_-(x',y)\) 是给定 \(x',y\) 后第一臂标签的条件期望。真实条件积分给
\[
 E[r_-(x',y)\mid x,y]=r(x,y),\qquad
 E|r_-(x',y)-r(x,y)|^2
     =M^{-1}\left[\int w_+ w_- r_-^2-\|d\|_2^2\right].           \tag{421}
\]
\(L^2\) 范数对核使用双方 Haar。沿任一臂或从另一缝出发，完全相同。这里起初两臂可不同长，移动后的联合密度由两个不同的因子 \(w_+,w_-\) 给出。

## 2　只付稍宽的弯曲

有绝对常数 \(C\)，对一切盒长、裸耦合及格距满足
\[
       \boxed{\quad E|r_-(x',y)-r(x,y)|^2
                              \le C\frac{\delta}{\eta}J_+ .\quad}   \tag{422}
\]
没有预设有限格的 \(J_+\) 一致有界。证明令
\(L(u)=S(u)-S(R)+m(u-R)\)，则 \(L(R)=L'(R)=0\)。由凸性，
\(0\le L(u)\le J_+\) 于 \([t-\eta,2R-t+\eta]\)。在 \(u=t,2R-t\) 的两份谱律上，有
\[
     E_{\nu_u}\exp[s(E-m)]=\exp[L(u-s)-L(u)],\qquad |s|\le\eta.
\]
若 \(J_+\le1\)，则 \(E_{\nu_u}[\cosh(\eta(E-m))-1]\le C J_+\)。若 \(J_+>1\)，取 \(h=\eta/J_+\)，沿两侧的线段凸性给 \(L(u\pm h)-L(u)\le1\)，所以 \(E_{\nu_u}[\cosh(h(E-m))-1]\le C\)。对于 \(0\le\delta/h\le1/4\)，
\[
            |e^{\pm\delta z}-1|^2
                        \le C(\delta/h)^2(\cosh(hz)-1)
\]
由近零二阶与远区指数直接得到。在第一种情形取 \(h=\eta\)。第二种情形若 \(\delta/h>1/4\)，(422) 由有界性已经成立。其余情形按谱计算
\[
     \|w_\pm-w\|_2+\|d_\pm-d\|_2
         \le C\frac{\delta}{\eta}
                    \begin{cases}
                       \sqrt{J_+},&J_+\le1,\\
                       J_+,&J_+>1 .
                    \end{cases}                                    \tag{423}
\]
特别 \(\|d_-\|_2+\|d\|_2\le C\min(1,\sqrt{J_+})\)，由 (420) 及 (423)。将 (421) 方括号写为
\[
   \langle w_+-w_-, w_-r_-^2\rangle
                               +\|d_-\|_2^2-\|d\|_2^2 .
\]
第一项中 \(\|w_-r_-^2\|_2\le\|d_-\|_2\)，第二项为平方差。同用 (423) 即得 (422)。公共截距与真空斜率已消去，中心 \(m\) 只用于估计，实际抽样中没有倾斜权残留。

## 3　任意厚度有限的局部报告

从两张缝向两臂各读厚度至多 \(h_1,h_2\)，\(h_1+h_2=\delta\)。这一次令 \(x',y'\) 为第一臂两端向内移动后的端片。令 \(\mathcal V\) 由这四段的全部真实坐标包括原缝、端片及额外独立种子生成。两臂长度的标签不直接报告。条件积分给
\(E[\sigma_1\mid\mathcal V]=r_-(x',y')\)，且 (421)–(422) 对这一读数与 \(r(x,y)\) 的差照旧成立。确实传播在两边分别乘 \(C_{h_1}\)、\(C_{h_2}\)，核作为同一转移的函数彼此对易，两个长度相加，\(h_i=0\) 时该边无需传播。对第二臂也相同。若 \(\mathcal T\subset\mathcal V\) 只报告局部结果，设
\[
    v_{\mathcal T}=E|E[\sigma_1\mid\mathcal T]|^2,\qquad
                    e_{\mathcal T}=E\operatorname{Var}(r\mid\mathcal T).
\]
则
\[
  v-e_{\mathcal T}-2\sqrt{C e_{\mathcal T}\delta J_+/\eta}
         \le v_{\mathcal T}
         \le v+C\delta J_+/\eta .                                  \tag{424}
\]
上端按条件投影及 (421)。下端令 \(D=r_-(x',y')-r\)，有 \(E[Dr]=0\)。
\(\|E[r\mid\mathcal T]\|_2^2=v-e_{\mathcal T}\)，展开
\(\|E[r+D\mid\mathcal T]\|_2^2\)，交叉项等于
\(2E[D(E[r\mid\mathcal T]-r)]\)，用 Cauchy 即得。

因此只要在同一真实混合律中压低未报告的条件方差，就能用单个二元标签读出 \(v\)。保留共同的随机平移只需再对平移求平均。报告可以是实际粗化结果，只须确认其全部反向依赖、标签和路径都能由 \(\mathcal V\) 及与圆长无关的通道生成。式 (424) 在 \(J\) 很大时会饱和，不能把 \(v\) 的小绝对误差直接当作 \(J\) 的小绝对误差。
