package com.example.web

import android.content.Context
import android.net.Uri
import android.webkit.JavascriptInterface
import android.webkit.WebResourceResponse
import java.io.IOException

object ProbLabAssets {
  const val VIRTUAL_HOST = "appassets.androidplatform.net"
  const val ENTRY_URL = "https://$VIRTUAL_HOST/assets/problab.html"
  private const val ASSETS_PREFIX = "/assets/"

  fun shouldIntercept(context: Context, url: Uri?): WebResourceResponse? {
    if (url == null || url.scheme != "https" || url.host != VIRTUAL_HOST) {
      return null
    }
    val path = url.path ?: return null
    if (path == "/favicon.ico") {
      return WebResourceResponse(
        "image/x-icon",
        null,
        204,
        "No Content",
        emptyMap(),
        java.io.ByteArrayInputStream(ByteArray(0)),
      )
    }
    if (!path.startsWith(ASSETS_PREFIX)) {
      return null
    }
    val assetRelativePath = path.removePrefix(ASSETS_PREFIX).trimStart('/')
    if (assetRelativePath.isEmpty() || assetRelativePath.contains("..")) {
      return null
    }
    return try {
      val inputStream = context.assets.open(assetRelativePath)
      val mimeType = guessMimeType(assetRelativePath)
      val encoding = if (mimeType.startsWith("text/") || mimeType == "application/javascript") "UTF-8" else null
      WebResourceResponse(mimeType, encoding, inputStream)
    } catch (_: IOException) {
      null
    }
  }

  private fun guessMimeType(path: String): String =
    when {
      path.endsWith(".html", ignoreCase = true) -> "text/html"
      path.endsWith(".js", ignoreCase = true) -> "application/javascript"
      path.endsWith(".css", ignoreCase = true) -> "text/css"
      path.endsWith(".png", ignoreCase = true) -> "image/png"
      path.endsWith(".svg", ignoreCase = true) -> "image/svg+xml"
      path.endsWith(".json", ignoreCase = true) -> "application/json"
      else -> "application/octet-stream"
    }

  /**
   * Injects native Android bridges for CSV export, PDF/Print, hardware Back navigation sync,
   * and live system bar theme synchronization without altering bundled HTML behavior.
   */
  val BRIDGE_INJECTION_JS: String =
    """
    (function() {
      if (window.__probLabAndroidBridged) return;
      window.__probLabAndroidBridged = true;

      window.csv = function() {
        try {
          var r = [['Modül', 'Deneme', 'Seed', 'Sonuç', 'Frekans', 'Deneysel P', 'Kuramsal P']];
          if (typeof LOG !== 'undefined' && typeof NM !== 'undefined') {
            Object.keys(LOG).forEach(function(k) {
              var o = LOG[k];
              if (!o || !o.L) return;
              o.L.forEach(function(l, i) {
                r.push([NM[k] || k, o.n, o.sd || '', l, o.f[i], o.f[i] / o.n, o.t[i]]);
              });
            });
          }
          if (r.length < 2) {
            if (typeof toast === 'function') toast('Önce en az bir deney çalıştır.');
            return;
          }
          var csvBody = '\ufeff' + r.map(function(row) {
            return row.map(function(v) {
              return '"' + (typeof v === 'number'
                ? String(v).replace('.', ',')
                : String(v).replace(/"/g, '""')) + '"';
            }).join(';');
          }).join('\n');
          if (window.AndroidBridge && window.AndroidBridge.exportCsv) {
            window.AndroidBridge.exportCsv('problab-sonuclar.csv', csvBody);
          }
        } catch (err) {
          if (typeof toast === 'function') toast('CSV dışa aktarma hatası.');
        }
      };

      window.print = function() {
        if (window.AndroidBridge && window.AndroidBridge.printReport) {
          window.AndroidBridge.printReport();
        }
      };

      function notifyNav() {
        if (!window.AndroidBridge || !window.AndroidBridge.onNavState) return;
        var active = document.querySelector('main section:not([hidden])');
        var secId = active ? active.id : 'h';
        var rpt = document.getElementById('rpt');
        var tp = document.getElementById('tp');
        var tb = document.getElementById('tb');
        var exq = document.getElementById('exq');
        var overlayOpen =
          !!(rpt && !rpt.hidden) ||
          !!(tp && !tp.hidden) ||
          !!(tb && tb.classList.contains('open')) ||
          !!(exq && exq.value && exq.value.trim().length > 0);
        window.AndroidBridge.onNavState(secId, overlayOpen);
      }

      if (typeof window.go === 'function') {
        var origGo = window.go;
        window.go = function(id) {
          var res = origGo.apply(this, arguments);
          notifyNav();
          return res;
        };
      }

      if (typeof MutationObserver !== 'undefined') {
        var rptEl = document.getElementById('rpt');
        if (rptEl) {
          new MutationObserver(notifyNav).observe(rptEl, {
            attributes: true,
            attributeFilter: ['hidden']
          });
        }
        var tpEl = document.getElementById('tp');
        if (tpEl) {
          new MutationObserver(notifyNav).observe(tpEl, {
            attributes: true,
            attributeFilter: ['hidden']
          });
        }
        var tbEl = document.getElementById('tb');
        if (tbEl) {
          new MutationObserver(notifyNav).observe(tbEl, {
            attributes: true,
            attributeFilter: ['class']
          });
        }
      }
      var exqEl = document.getElementById('exq');
      if (exqEl) {
        exqEl.addEventListener('input', notifyNav);
      }

      function notifyTheme() {
        if (!window.AndroidBridge || !window.AndroidBridge.onThemeChanged) return;
        var mode = (document.documentElement.dataset.theme || 'dark');
        var isDark = mode !== 'light';
        var bg = getComputedStyle(document.documentElement).getPropertyValue('--bg').trim();
        window.AndroidBridge.onThemeChanged(isDark, bg || (isDark ? '#0b1020' : '#f4f6fc'));
      }

      if (typeof window.applyTheme === 'function') {
        var origTheme = window.applyTheme;
        window.applyTheme = function() {
          var res = origTheme.apply(this, arguments);
          notifyTheme();
          return res;
        };
      }

      notifyNav();
      notifyTheme();
    })();
    """.trimIndent()
}

class ProbLabJsBridge(
  private val onExportCsv: (filename: String, content: String) -> Unit,
  private val onPrintReport: () -> Unit,
  private val onNavState: (sectionId: String, isReportOpen: Boolean) -> Unit,
  private val onThemeChanged: (isDark: Boolean, bgColorHex: String) -> Unit,
) {
  @JavascriptInterface
  fun exportCsv(filename: String, content: String) {
    onExportCsv(filename, content)
  }

  @JavascriptInterface
  fun printReport() {
    onPrintReport()
  }

  @JavascriptInterface
  fun onNavState(sectionId: String, isReportOpen: Boolean) {
    onNavState.invoke(sectionId, isReportOpen)
  }

  @JavascriptInterface
  fun onThemeChanged(isDark: Boolean, bgColorHex: String) {
    onThemeChanged.invoke(isDark, bgColorHex)
  }
}
