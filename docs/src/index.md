````@raw html
---
# https://vitepress.dev/reference/default-theme-home-page
layout: home

hero:
  name: "EntropyScaling.jl"
  text: Documentation
  image:
    src: /logo.svg
    alt: EntropyScaling.jl
  tagline: Transport property modeling based on entropy scaling and equations of state
  actions:
    - theme: brand
      text: Getting started
      link: /getting_started
    - theme: alt
      text: First tutorial
      link: /tutorials/literature_models
    - theme: alt
      text: View on GitHub
      link: https://github.com/se-schmitt/EntropyScaling.jl

features:
  - icon: 💧
    title: Viscosity, thermal conductivity, diffusion
    details: Model transport properties in all fluid phases based on few experimental data
    link: /transport_properties

  - icon:
      src: /clapeyron_logo.svg
      alt: Clapeyron
      width: 122
      height: 48
    title: Built on Clapeyron.jl
    details: Use the rich thermodynamics solvers from Clapeyron.jl
    link: https://github.com/ClapeyronThermo/Clapeyron.jl

  - icon: 📈
    title: Fit a custom model
    details: Fit entropy scaling models to your own experimental data with just a few lines of code
    link: /tutorials/fitting
---
````

## Overview

Transport property modeling based on entropy scaling and equations of state (EOS).

This package provides methods to model

- the viscosity,
- the thermal conductivity, and
- diffusion coefficients

in a physically sound way. For the EOS calculations, additional packages need to be imported.
Alternatively, custom EOS functions can be defined. Implementations of EOS models are *not*
included in this package.

Entropy scaling makes use of the fact that transport properties can be scaled such that the
scaled transport property $Y^{\rm s}$ is a univariate function of the configurational (or
residual) entropy $s_{\rm conf}$, i.e.

$$Y^{\rm s} = Y^{\rm s}\left(s_{\rm conf}\right).$$

Entropy scaling enables the prediction of transport properties in all fluid phases based on
few experimental data.
