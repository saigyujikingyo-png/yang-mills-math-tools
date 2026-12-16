# 原方体的两片与一条边

## 1　有限格上的对数读法

令 \(0<s<R\) 为原格时长，\(K_s=(T/\|T\|)^{s/a}\)，\(Z_s=\operatorname{Tr}K_s\)，\(D_s(x)=K_s(x,x)\)，\(\pi_s=D_s/Z_s\)。对两完整片的联合密度 \(p_s(x,y)=K_s(x,y)K_{R-s}(x,y)/Z_R\) 写
\(I_s=D(p_s\Vert\pi_R\otimes\pi_R)\)。
用 \(N_s(x,y)=K_s(x,y)/\sqrt{D_s(x)D_s(y)}\in(0,1]\)，有
\[
 \begin{split}
 I_s&+D(\pi_R\Vert\pi_s)+D(\pi_R\Vert\pi_{R-s})
       +E_{p_s}[-\log(N_s N_{R-s})]\\
    &=S(s)+S(R-s)-S(R).                                           \tag{21}
 \end{split}
\]
只要把两因子的对角权移入对数即可。\(N_s\le1\) 由正谱核给出，甚至 \(s/a\) 为奇数时也成立。概率密度只用整格长度。保留共享的 \(\pi_R\)，不可用真空边缘替换。

对 \(1\le s\le R/2\)，[COOL (11)–(12)](COOL.md) 给
\[
  \limsup_N I_s/R^3\le C/s,\qquad
  \limsup_N (I_s-I_{s+1})/R^3\le C'/s^2\quad (s\in\mathbb N,\ s\ge3).
                                                                    \tag{22}
\]
第二式用 [DROP](../physical-audit84/DROP.md) 的离散凸性。令 \(k=\lfloor s/2\rfloor\)，则
\((s-k)(I_s-I_{s+1})\le I_k\)。这两项是原方体上的结论。记 \(d_*(s)=\liminf_R\liminf_N (I_s-I_{s+1})/R^3\)。如有任一支撑相在 \((0,g)\) 中有谱，则
\[
                  c_g e^{-2gs}\le d_*(s)\le C'/s^2 .              \tag{23}
\]
固定整数 \(s\)，第一项也给 \(\liminf_R\liminf_N I_s/R^3\ge d_*(s)\)，不能由 \(I_s\to0\) 直接断定其指数。

## 2　缩到真实随机前缀

沿用 [第 84 轮 (A67)–(A74)](../physical-audit84/PREDICT.md) 的读取规则及同一有界实解析类函数。特别 \(m=m(s)\) 取 \(b_m\ge\sqrt{s}\log(2+s)\) 的第一合格层，\(W_s\) 是含真实输出噪声的整条粗带。\(v_{R,N}(s)\) 为给随机次序中当前边以前的全部资料和 \(W_{s+1}\) 后，再加上整带 \(W_0\) 所获得的预测改善。设 \(\ell_m=(\#W_s)/R^3\)，则
\[
  0\le\ell_{m(s)}\limsup_R\limsup_N v_{R,N}(s)
               \le C/s^2\qquad (s\ge4).                            \tag{24}
\]
用 (A72) 的精确链式均值、Pinsker、(A73) 以及 (22) 对 \(s-1\) 的上端即可。这里上极限也成立，因为 (22) 对每盒是上极限，\(R^{-1}\) 的余项在第二步消失，\(e^{-c b_m^2}\) 比任意固定幂还小。

若要以该项付质量，仍需把 (24) 右端改为具有固定正指数的上端，或沿保持原先后顺序的无界时距子列得到这种上端。单边量自身含有 \(\ell_m^{-1}\)，这个由细化造成的快速衰减不产生固定正物理指数。
