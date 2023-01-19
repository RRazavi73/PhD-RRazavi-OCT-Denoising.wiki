## **Study of Atomic Representation: Combining Appropriate Atoms for OCT Images**

\subsection{Atomic Representation}

In this section, we will discuss the decomposition of an OCT image using different non-data-adaptive transforms. The atomic representation of the image is obtained as a basis or frame representation, where all information of the image is then contained in the obtained basis or frame coefficients. \cite{our paper}

Depending on the geometry of the image, the point singularities can be well detected by the tensor-product wavelet transform \cite{wave}, edge singularities can be sparsely represented by the Dual-Tree Complex Wavelet Transform (DTCWT) \cite{dtcwt}, Wedgelets \cite{Wedg}, Curvelets \cite{Curve}, Shearlets \cite{Shear}, or the Ellipselets transform \cite{Ell}.

We briefly summarize the mentioned transforms chronologically in image processing applications, and their advantages and drawbacks, in the following subsections.

\subsubsection{Two-dimensional Discrete Cosine Transform (DCT)}
The DCT has many applications in signal and image processing as image and audio compression, noise removal, high-performance scientific computing, derivative computation, and mainly frequency spectrum analysis, to mention a few \cite{dctD}, \cite{DCTA}, \cite{DCTD}.
Most of the time the so-called DCT-II is employed, but there exist also other DCT transforms, see
The two-dimensional (2D) DCT is not an X-let transform. Differently from all other transforms that we will apply, the DCT is given here already as a transform that does not apply on functions but on discrete data, i.e., it maps from ${\mathbb R}^{N_{1} \times N_{2}} \to {\mathbb R}^{N_{1} \times N_{2}}$. 
 
For a given discrete image ${\mathbf X} = (X_{k_{1},k_{2}})_{k_{1},k_{2}=0}^{N_{1}-1,N_{2}-1}\in {\mathbb R}^{N_{1} \times N_{2}}$  the 2D-DCT maps ${\mathbf X}$ to 
$\hat{\mathbf X} = (\hat{X}_{n_{1},n_{2}})_{n_{1},n_{2}=0}^{N_{1}-1,N_{2}-1}$, and since it is an orthogonal transform, the inverse 2D DCT-II can be presented analogously, 
\begin{equation*}
\begin{split}
& %\mbox{\textbf{DCT-II:} } 
\hat{{X}}_{n_{1},n_{2}}= \varepsilon_{n_{1}}\varepsilon_{n_{2}} \sum_{k_{1}=0}^{N_1-1} \sum_{k_{2}=0}^{N_2-1} {X}_{k_{1},k_{2}} %\underbrace{
\cos \left(\frac{\pi (2 k_{1}+1) n_1}{2 N_1}\right)\\
& \cos \left( \frac{\pi (2 k_{2}+1) n_2 }{2 N_2}\right)
%}_{= \phi_{k_{1},k_{2}}(n_1,n_2)}
,  n_i = 0, \ldots, N_i-1, i =1, 2. \\
& %\mbox{\textbf{inverse}: } 
{X}_{k_{1},k_{2}} = \sum_{n_1=0}^{N_1-1} \sum_{n_2=0}^{N_2-1} \varepsilon_{n_{1}}\varepsilon_{n_{2}}  \hat{{X}}_{n_{1},n_{2}} %\underbrace{
\cos \left(\frac{\pi (2 k_{1}+1) n_1}{2 N_1}\right) \\
& \cos \left(\frac{\pi (2 k_{2}+1) n_2}{2 N_2}\right)
%}_{= \phi_{k_{1},k_{2}}(n_1,n_2)}
, k_{i} = 0, \ldots, N_i-1, i =1, 2. \\
& \varepsilon_{n_{\ell}}:= \begin{cases} \sqrt{\frac{1}{N_{\ell}}} & , 1 \leq n_{\ell} \leq N_{\ell}-1 \\ \sqrt{\frac{2}{N_{\ell}}} & , n_{\ell}=0\end{cases}, \mbox{ for } {\ell}=1,2 .
\end{split}
\end{equation*}
see e.g. \cite{dctD,PPST}. 
The 2D DCT-coefficients $\hat{{X}}_{n_{1},n_{2}}$ of ${\mathbf X}$ provide information on the amplitudes of different frequencies appearing in ${\mathbf X}$. Applying 2D DCT on an image gives sparse representations of periodic texture as shown in many applications \cite{DCTA}. There are fast algorithms available with a complexity of ${\mathcal O}(N_{1}N_{2} \log(N_{1}N_{2}))$, see e.g. \cite{dctD, PPST}.

However, the application of the 2D DCT to the complete image ${\mathbf X}$ is not always favorable since the underlying cosine basis functions are not localized in space but periodic. Discontinuities in images that do not appear periodically lead to a slow decay of the DCT coefficients.
To achieve localization in space, one can apply the 2D DCT to smaller image blocks or introduce the so-called short-time DCT, where we apply a convolution with a localized window function to ${\mathbf X}$ before applying the 2D-DCT. 

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
\subsubsection{Discrete Wavelet Transform (DWT) and Dual-Tree Complex Wavelet Transform (DT-CWT)}
The desire for a new basis for signal analysis in  $L^{2}({\mathbb R})$  which is localized in space and in frequency led to a bunch of different constructions of wavelet bases, where the orthogonal Meyer wavelets with compact support in frequency (Fourier) domain,  orthogonal Daubechies wavelets with compact support in the space domain,   as well as biorthogonal spline wavelets, are the most used bases \cite{wave}. In the one-dimensional setting the wavelet bases are usually constructed using a so-called multiresolution analysis to obtain a (refinabe) scaling function $\phi$ with $\hat{\phi}(0) >0$ and a mother wavelet function $\psi$ with $\hat{\psi}(0) =0$ (where $\hat\phi$ denotes the Fourier transform of $\phi$). The mother wavelet function $\psi$ can always be represented as a linear combination of $\phi(2 \cdot -k)$ for $k \in {\mathbb Z}$. 
A basis of $L^{2}({\mathbb R})$ can be given by translation and dilation of one mother wavelet $\psi$, i.e., the basis is of the form  $\{{\psi}_{j,k}=2^{j/2}{\psi}(2^j \cdot - k): j,k\in \mathbb{Z}\}$, such that any signal $f \in L^{2}({\mathbb R})$ can be represented as
\begin{equation*}
\begin{split}
           & f = \sum_{j \in \mathbb{Z}} \sum_{k \in \mathbb{Z}} \left\langle f, \tilde{\psi}_{j,k} \right\rangle_{L^{2}} \,  {\psi}_{j,k} .
\end{split}
\end{equation*}
where $\tilde{\psi}_{j,k}= {\psi}_{j,k}$, if the wavelet basis is orthogonal, otherwise $\tilde{\psi}_{j,k}$ denotes the dual (biorthogonal) wavelet function.
Here $\left\langle f, \tilde{\psi}_{j,k} \right\rangle_{L^{2}}$ are called wavelet coefficients, which decay quickly, if $f$ is (locally) smooth. 
There are fast algorithms available for the discrete wavelet transform, which can be conducted using a so-called wavelet filter bank consisting of convolution and down-sampling operators.
The fast discrete wavelet transform can be extended to the two-dimensional case by a tensor product approach. 


However, there are several drawbacks of the DWT that were pointed out in the literature \cite{dtcwt}. In the first place is the missing shift invariance property. Wavelet coefficients are highly sensitive to small shifts in the data which causes apparent artifacts in the reconstructed image. 
Further, around the point or edge singularities, several large wavelet coefficients appear with changing signs. Iterated discrete-time downsampling and passing through low-pass and high-pass filters are the main steps of computing the wavelet coefficients and the major reason for aliasing effects. Performing any signal or image processing operation such as thresholding, filtering, or quantization of the coefficients unbalances the relationship between the forward and inverse transforms and causes artifacts in the outcome. Finally, the simple tensor product DWT covers only four main directions well, see Fig. \ref{fig:DD}, i.e., it is not rotationally invariant, which is a disadvantage for modeling the geometrical features in an image.
\medskip


To overcome the mentioned problems of the wavelet transform, the Complex Wavelet Transform (CWT) has been introduced in \cite{dtcwt}. The CWT is based on a complex-valued scaling function $\phi = \phi_{1} + i \, \phi_{2}$  and a complex wavelet function $\psi = \psi_1 + i \psi_2 $.  These functions are constructed such that the imaginary part $\psi_{2}$ is approximately the Hilbert transform of $\psi_{1}$ to achieve an approximatively analytic signal  $\psi$.
% and similarly for $\phi$.  
 As a complex function, $\psi$ can be also rewritten as $\psi(t) = A(t) \, {\mathrm e}^{{\mathrm i} \varphi(t) }$ with the non-negative envelope function $A(t)$ and the phase function $\varphi(t)$. The obtained complex wavelet dictionary is no longer a basis but a (tight) frame for $L^{2}({\mathbb R})$ with redundancy factor $2$. 

The discrete Dual-Tree CWT (DTCWT) employs two (real) wavelet filter banks, one for the real part and one for the imaginary part, where the filters of each of these filter banks are designed such that the overall transform is approximately analytic. 
This transform can also be extended to the two-dimensional case, see \cite{dtcwt}.
The transform then achieves nearly shift invariance and nearly rotation invariance supporting sparse detection of eight directions. Fig. \ref{fig:DD} illustrates the difference between the directionality selectivity of DTCWT and DWT in the frequency plane.


\begin{figure}[h!]
\centering
\begin{subfigure}{0.24\textwidth}
    \includegraphics[width=1.1\textwidth]{images/DSD.PNG}
    \caption{}
    \label{fig:DSD}
\end{subfigure}
\begin{subfigure}{0.24\textwidth}
    \includegraphics[width=\textwidth]{images/Directionality.PNG}
    \caption{}
    \label{fig:DD}
\end{subfigure}
\hfill
\begin{subfigure}{0.24\textwidth}
    \includegraphics[width=\textwidth]{images/shearlet tiling.png}
    \caption{}
    \label{fig:SH}
\end{subfigure}
\begin{subfigure}{0.24\textwidth}
    \includegraphics[width=\textwidth]{images/Ridglet tiling 2.png}
    \caption{}
    \label{fig:RT}
\end{subfigure}
\hfill
\begin{subfigure}{0.24\textwidth}
    \includegraphics[width=\textwidth]{images/Curvelet tiling 2.png}
    \caption{}
    \label{fig:CT}
\end{subfigure}
\begin{subfigure}{0.24\textwidth}
    \includegraphics[width=\textwidth]{images/Ellipselet tiling 2.png}
    \caption{}
    \label{fig:ET}
\end{subfigure}

\caption{(A) DCT, ST-DCT, and DWT tiling in the frequency domain. (B) Directionality DWT and DT-CWT. The tiling  of the (C) Shearlet, (D) Ridgelet, (E) Curvelet, and (F) Ellipselet transforms in the frequency domain.}
\label{fig:diffTs}
\end{figure}  

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
\subsubsection{Ridgelet Transform and Curvelet Transform}
The missing rotation invariance of the tensor-product wavelet approach motivated further more sophisticated multi-scale frame constructions.  To detect the straight-line singularities, the theory of Ridgelets was proposed \cite{ridge}. Systems of bivariate Ridgelet functions use translations, dilations, and rotations of one function $\psi$ and are of the form
$$\psi_{a, b, \theta}(x_{1},x_{2}) =  a^{-1 /2}\psi((x_1\cos (\theta) + x_2\sin (\theta) - b)/a),$$
where $\psi$ is a smooth localized  function  with $\int_{{\mathbb R}} |\hat\psi(\omega)|^{2}/\omega^{2} d \omega < \infty$. Here $a$ denotes the scale, $b$  the position, and  $\theta$  the rotation angle. In particular, the rigdelet function $\psi_{a, b, \theta}$ is constant along lines $x_{1} \cos \theta + x_{2} \sin \theta = \text{const}$. 
Fast implementations of the discrete ridgelet transform employ the fast discrete NFFT-based Radon and translation-invariant discrete Wavelet transform, see e.g. \cite{FM2006}.
 Fig. \ref{fig:RT} represents the frequency domain partition of the Ridgelet transform. 

Ridgelets are also called first-generation Curvelets. The system of Curvelets was introduced \cite{Curve} to detect not only line singularities but also curve singularities. The Curvelet frame also consists of functions which are obtained by translation and rotation of one basic dilated Curvelet function $\psi$, and the atoms of the Curvelet frame smoothly approximate the characteristic functions of wedges in the frequency domain, see Fig. \ref{fig:CT}.
Suitable Curvelet basis functions are well-localized in the space and frequency domain and this results in high directional selectivity. This over-complete system of atoms allows a sparse representation of piecewise smooth image functions with edge singularities along smooth curves \cite{Curve}. However, for curve singularities with less smoothness, the Curvelet representations are no longer optimal.
The discrete Curvelet transform often uses a pseudo-polar grid in the frequency domain, see e.g. \cite{candes2, curve2}.

\subsubsection{Shearlet Transform}
Another non-data-adaptive transform is the Shearlet transform \cite{Shear,shear2}. A (regular) discrete Shearlet function system consists of functions of the form,
\begin{equation*}
\begin{split}
& \psi_{j, k, m} = 2^{3j/4} \psi\left(S_{k} A_{2^{j}} \cdot-m\right), \quad  j, k \in \mathbb{Z}, m \in \mathbb{Z}^{2} \\
& \text{with} \quad A_{2^{j}}=\left(\begin{array}{cc}
2^{j} & 0 \\
0 & 2^{j/2}
\end{array}\right), \; S_k=\left(\begin{array}{cc}
1 & k \\
0 & 1
\end{array}\right),
\end{split}
\end{equation*}
where $\psi$ is a tensor product of one-dimensional Wavelet functions,  $ A_{2^{j}}$ is a dilation matrix, and $S_k$ is a shear matrix.
The Shearlet frame has some similarities to the Curvelet system but has different algebraic structures. It is possible to construct a tight  Shearlet frame for $L^{2}(\mathbb{R}^2)$ in the well-chosen discrete setting \cite{shear2}.
There are different Shearlet constructions available, in particular constructions with compactly supported frame functions either in the frequency domain or in the space domain.
Although the Shearlet decomposition provides an acceptable sparse representation, the reconstruction results usually have artifacts around sharp discontinuities. The frequency tiling of the Shearlet transform is presented in Fig. \ref{fig:SH}. 
For algorithms for the discrete Shearlet transform we refer to \cite{shear2,shear3, Guo}.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
\subsubsection{Ellipselet Transform}
The Circlet transform is based on a frame of atoms with essential support on circular rings with different radii, which can be shifted in ${\mathbb R}^{2}$ \cite{circlet}. In the frequency domain,  the frame atoms are constructed in polar coordinates as a product of a one-dimensional band-pass function (Wavelet), that depends only on the radius, and a modulation factor depending on the angle.  
 Generalizing this idea, another frame has been introduced in \cite{Ell}, where frame atoms with elliptical shapes in the frequency domain have been introduced to optimally detect objects having an ellipse, circle, or curved shape. 
 The Ellipselet construction uses a specific norm to achieve the elliptic shape of the frame atoms.  Tilling of the frequency domain of the Ellipselet transform with four basis functions (at angles $0^{\circ}$, $90^{\circ}$, $-45^{\circ}$, and $45^{\circ}$) is shown in Fig. \ref{fig:ET}. The results show that curves are preserving well but not the background texture area since the selected oscillating function such as wavelet is involved.

\bigskip


The different frequency tilings given in Figure \ref{fig:diffTs} show how the partition of the frequency domain is achieved in different ways by the considered non-adaptive transforms.
%The theory and mathematics behind each one of these transforms are available in detail.
We conclude that each of the non-data-adaptive transforms may present some specific data in a sparse way, yet, may perform poorly for other types of data. Since the basis or frame functions are a prior defined, the result is highly dependent on the geometrical characteristics of the input image. Therefore, selecting the more appropriate transforms and combining them  may lead to a better denoising performance.
\medskip

Among the above transforms, DCT presents the texture of OCT images the best. DT-CWT presents the non-texture parts specifically the layers the best.
The Curvelet transform well represents the line and curves singularities (the layers in the OCT images). 
The Ellipselet transform behaves consistently for different types of OCT images and presents the singularities sufficiently well but not the texture area. Hence, the basis or frame functions corresponding to these four transforms will be used to be our representative atom selections for OCT images. Since each of these transforms serves a purpose, one is well suited  for capturing the texture but not the non-texture parts, and the other reverse, we are interested in designing a redundant dictionary that includes the DCT, DTCWT, Curvelet, and Ellipselet atoms. Our goal is to exploit the advantages of these transforms in one redundant transform.
Our approach to reaching this purpose is presented in the next subsections. 