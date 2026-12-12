# 任意有限周期的正负对照

用 [AXIS (1052)](AXIS.md)，\(n=L_i,\ a=n/L_j,\ b=n/L_k\)。以下三条不作极限，对所有整数周期 \(L_\alpha\ge4\) 同时成立，
\[
 \boxed{\quad
 \begin{array}{rl}
    n\ge\max(L_j,L_k) &\Longrightarrow\quad D_i/n>1/50,\\
    3n\le\max(L_j,L_k) &\Longrightarrow\quad D_i/n<-1/100,\\
    2n\le\min(L_j,L_k) &\Longrightarrow\quad D_i/n<-1/500 .
 \end{array}\quad}                                                  \tag{1063}
\]
因此每个立方格上的快能二次项均严格负。任取 \(m\ge4\)，格 \((m,2m,2m)\) 的短轴和长轴给严格相反的符号。这个比较在扣掉普通 \(p=0\) 块后成立。全协变迹的绕线非负性仍如 [第 71 轮 (1013)](../small-flat71/SPECTRAL.md)。

## 1　轴上的正项

记 \(\vartheta=\pi/(2n)\)，则
\[
         \frac{1+\sqrt2}{16\sqrt2}\le A_n
         \le \frac1\pi\left(1-\frac23(1-2^{-3/2})\right)
                         <0.1812.                                 \tag{1064}
\]
下端以 \(h(t)\ge2^{-3/2}\sin t\) 及 \(\sum_{r=1}^{n-1}\sin(\pi r/n)=\cot\vartheta\) 即得，\(\vartheta\cot\vartheta\) 在此区间随 \(\vartheta\) 递减。上端用凸函数 \((1+x)^{-3/2}\) 在 \([0,1]\) 上的端点弦上界。在同一网格，
\[
       \sum\sin^3(\pi r/n)
          =(3\cot\vartheta-\cot(3\vartheta))/4
          \ \ge\ (2/3)\cot\vartheta .
\]
因为 \(3\vartheta<\pi/2\)，\(\cot(3\vartheta)\le\cot\vartheta/3\)。再用 \(\cot\vartheta\le1/\vartheta\) 即证。

## 2　长轴的横块上端

若 \(n\) 最大，记 \(m= k^2+l^2+1_{\{|k|=1\}}+1_{\{|l|=1\}}\)。对 \(\ell=(k,l)\ne0,\ |s|\le\pi n\)，有
\[
       R_n(y)\ \ge\
          8\,\operatorname{arsinh}\big(\sqrt{m+(s/(2\pi))^2}/2\big).
\]
事实上 \(n|\sin(\pi k/L_j)|\ge2|k|\)，在 \(|k|=1\) 还能用 \(n\sin(\pi/n)\ge2\sqrt2\)。另一轴同理，连续轴用 \(n|\sin(s/(2n))|\ge |s|/\pi\)。代入 \(R_n\) 的定义，再用 \(t\operatorname{arsinh}(u/t)\) 对 \(t\) 递增，取 \(t=n\ge4\)。

写 \(x=|s|/(2\pi)\)。由四倍角公式，\(B(8\operatorname{arsinh}(\sqrt u/2))=2/[u(u+4)(u+2)^2]\)。故 (1052) 中每个横块扣除至多
\[
 \begin{split}
 I_m&=\int_0^\infty\frac{2\,dx}
            {(x^2+m)(x^2+m+4)(x^2+m+2)^2}\\
    &=\frac{\pi}{16}\left(m^{-1/2}-(m+4)^{-1/2}
                                   -2(m+2)^{-3/2}\right).
 \end{split}                                                        \tag{1065}
\]
第二式为部分分式积分。放宽到全部整数横格，前两圈 \(\max(|k|,|l|)\le2\) 的总和
\(4I_2+8I_4+8I_6+4I_8<0.062\)。
从第三圈起，\(I_m\le (5\pi/16)m^{-7/2}\)，由 \(2\int_0^\infty(x^2+m)^{-4}dx\) 即得。因此剩余总和至多
\[
    (5\pi/2)\sum_{r\ge3}r^{-6}
             \le(5\pi/2)\big(3^{-6}+1/(5\cdot3^5)\big)<0.018.
\]
与 (1064) 合并得 (1063) 第一行。

## 3　短轴的横块下端

对任一横块给定 \(M\ge\nu_\ell>0\)。因 \(R_n\le R\)，其扣除量至少
\[
  \frac{1}{4\pi}\int_{-\pi n}^{\pi n} B(\sqrt{M^2+s^2})\,ds
   \ \ge\ \sqrt{\frac{M}{2\pi}}
      \left(e^{-M}+\sqrt2 e^{-2M}\right)
                   -\frac1{\pi(e^{4\pi}-1)}
      =:J_M .                                                       \tag{1066}
\]
在实线上使用 \(B(v)=2\sum_{r\ge1} r e^{-rv}\) 的前两项，以
\(\sqrt{M^2+s^2}\le M+s^2/(2M)\) 积分。再扣去 \(B(|s|)\) 在 \(|s|>\pi n\) 的尾上端，即得末项。

若 \(L_j\ge3n\)，则取 \(k=\pm1,\pm2,\ l=0\)，均在横余数内，总扣除至少
\(2J_{2\pi/3}+2J_{4\pi/3}>0.192\)。
交换两条横轴同理。若 \(L_j,L_k\ge2n\)，取 \(k^2+l^2=1,2,4,5\) 各圈，其总扣除至少
\[
       4J_\pi+4J_{\sqrt2\pi}+4J_{2\pi}+8J_{\sqrt5\pi}>0.184 .
\]
两式配 (1064) 就给余下两条。所有小数界均朝宽松一侧取，有限比较的有理区间核验见 [CERTIFICATE](CERTIFICATE.md) 与 [check.py](check.py)。
