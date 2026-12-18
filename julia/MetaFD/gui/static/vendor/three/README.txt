three.js r160 (npm three@0.160.0, MIT licence, see LICENSE.txt), vendored for the 3D-IC workspace (views/ic3d.js).
The page's Content-Security-Policy allows scripts from 'self' only, so the library is served from here, not a CDN.
  three.module.min.js   build/three.module.min.js, unchanged
  OrbitControls.js      examples/jsm/controls/OrbitControls.js, with `from 'three'` changed to `from './three.module.min.js'`
