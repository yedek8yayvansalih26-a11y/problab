package com.example.ui

import android.annotation.SuppressLint
import android.content.Context
import android.graphics.Color as AndroidColor
import android.print.PrintAttributes
import android.print.PrintManager
import android.webkit.WebResourceError
import android.webkit.WebResourceRequest
import android.webkit.WebResourceResponse
import android.webkit.WebSettings
import android.webkit.WebView
import android.webkit.WebViewClient
import android.webkit.WebChromeClient
import androidx.activity.compose.BackHandler
import androidx.activity.compose.rememberLauncherForActivityResult
import androidx.activity.result.contract.ActivityResultContracts
import androidx.compose.animation.AnimatedVisibility
import androidx.compose.animation.fadeIn
import androidx.compose.animation.fadeOut
import androidx.compose.foundation.background
import androidx.compose.foundation.layout.Arrangement
import androidx.compose.foundation.layout.Box
import androidx.compose.foundation.layout.Column
import androidx.compose.foundation.layout.Spacer
import androidx.compose.foundation.layout.WindowInsets
import androidx.compose.foundation.layout.fillMaxSize
import androidx.compose.foundation.layout.fillMaxWidth
import androidx.compose.foundation.layout.height
import androidx.compose.foundation.layout.padding
import androidx.compose.foundation.layout.safeDrawing
import androidx.compose.foundation.layout.size
import androidx.compose.foundation.layout.widthIn
import androidx.compose.material.icons.Icons
import androidx.compose.material.icons.rounded.Refresh
import androidx.compose.material.icons.rounded.Warning
import androidx.compose.material3.Button
import androidx.compose.material3.Icon
import androidx.compose.material3.LinearProgressIndicator
import androidx.compose.material3.MaterialTheme
import androidx.compose.material3.Scaffold
import androidx.compose.material3.SnackbarHost
import androidx.compose.material3.SnackbarHostState
import androidx.compose.material3.Text
import androidx.compose.runtime.Composable
import androidx.compose.runtime.DisposableEffect
import androidx.compose.runtime.getValue
import androidx.compose.runtime.mutableIntStateOf
import androidx.compose.runtime.mutableStateOf
import androidx.compose.runtime.remember
import androidx.compose.runtime.rememberCoroutineScope
import androidx.compose.runtime.setValue
import androidx.compose.ui.Alignment
import androidx.compose.ui.Modifier
import androidx.compose.ui.graphics.Color
import androidx.compose.ui.platform.LocalContext
import androidx.compose.ui.platform.testTag
import androidx.compose.ui.res.stringResource
import androidx.compose.ui.text.style.TextAlign
import androidx.compose.ui.unit.dp
import androidx.compose.ui.viewinterop.AndroidView
import androidx.lifecycle.Lifecycle
import androidx.lifecycle.LifecycleEventObserver
import androidx.lifecycle.compose.LocalLifecycleOwner
import com.example.R
import com.example.ui.theme.ProbLabNavyDark
import com.example.web.ProbLabAssets
import com.example.web.ProbLabJsBridge
import kotlinx.coroutines.Dispatchers
import kotlinx.coroutines.launch
import kotlinx.coroutines.withContext

@SuppressLint("SetJavaScriptEnabled")
@Composable
fun ProbLabScreen(
  onThemeSync: (isDark: Boolean, backgroundColor: Color) -> Unit,
  modifier: Modifier = Modifier,
) {
  val context = LocalContext.current
  val scope = rememberCoroutineScope()
  val snackbarHostState = remember { SnackbarHostState() }

  var loadProgress by remember { mutableIntStateOf(0) }
  var hasMainFrameError by remember { mutableStateOf(false) }
  var activeSection by remember { mutableStateOf("h") }
  var isReportOpen by remember { mutableStateOf(false) }
  var containerColor by remember { mutableStateOf(ProbLabNavyDark) }
  var pendingCsvContent by remember { mutableStateOf<String?>(null) }
  var webViewRef by remember { mutableStateOf<WebView?>(null) }

  val csvSavedMsg = stringResource(R.string.csv_saved)
  val csvErrorMsg = stringResource(R.string.csv_save_error)
  val printUnavailableMsg = stringResource(R.string.print_unavailable)
  val printJobName = stringResource(R.string.print_job_name)

  val createCsvLauncher =
    rememberLauncherForActivityResult(ActivityResultContracts.CreateDocument("text/csv")) { uri ->
      val csvData = pendingCsvContent
      pendingCsvContent = null
      if (uri != null && csvData != null) {
        scope.launch {
          val ok =
            withContext(Dispatchers.IO) {
              runCatching {
                  context.contentResolver.openOutputStream(uri)?.use { out ->
                    out.write(csvData.toByteArray(Charsets.UTF_8))
                  }
                }
                .isSuccess
            }
          snackbarHostState.showSnackbar(if (ok) csvSavedMsg else csvErrorMsg)
        }
      }
    }

  val canGoBackInLab = isReportOpen || activeSection != "h"
  BackHandler(enabled = canGoBackInLab) {
    val wv = webViewRef ?: return@BackHandler
    wv.evaluateJavascript(
      """
      (function() {
        var rpt = document.getElementById('rpt');
        if (rpt && !rpt.hidden) {
          rpt.hidden = true;
          return;
        }
        var tp = document.getElementById('tp');
        var tb = document.getElementById('tb');
        if ((tp && !tp.hidden) || (tb && tb.classList.contains('open'))) {
          if (tp) tp.hidden = true;
          if (tb) tb.classList.remove('open');
          var tg = document.getElementById('tg');
          if (tg) tg.setAttribute('aria-expanded', 'false');
          return;
        }
        var exq = document.getElementById('exq');
        if (exq && exq.value && exq.value.trim().length > 0) {
          exq.value = '';
          exq.dispatchEvent(new Event('input', { bubbles: true }));
          return;
        }
        if (typeof window.go === 'function') {
          window.go('h');
        }
      })();
      """.trimIndent(),
      null,
    )
  }

  val lifecycleOwner = LocalLifecycleOwner.current

  DisposableEffect(lifecycleOwner) {
    val observer = LifecycleEventObserver { _, event ->
      when (event) {
        Lifecycle.Event.ON_PAUSE -> webViewRef?.onPause()
        Lifecycle.Event.ON_RESUME -> webViewRef?.onResume()
        else -> Unit
      }
    }
    lifecycleOwner.lifecycle.addObserver(observer)
    onDispose {
      lifecycleOwner.lifecycle.removeObserver(observer)
      webViewRef?.apply {
        stopLoading()
        removeJavascriptInterface("AndroidBridge")
        (parent as? android.view.ViewGroup)?.removeView(this)
        destroy()
      }
      webViewRef = null
    }
  }

  Scaffold(
    modifier = modifier.fillMaxSize(),
    containerColor = containerColor,
    contentWindowInsets = WindowInsets.safeDrawing,
    snackbarHost = { SnackbarHost(hostState = snackbarHostState) },
  ) { innerPadding ->
    Box(modifier = Modifier.fillMaxSize().padding(innerPadding).background(containerColor)) {
      AndroidView(
        modifier = Modifier.fillMaxSize().testTag("problab_webview"),
        factory = { ctx ->
          WebView(ctx).apply {
            setBackgroundColor(AndroidColor.parseColor("#0B1020"))
            isFocusable = true
            isFocusableInTouchMode = true
            isVerticalScrollBarEnabled = true
            isHorizontalScrollBarEnabled = false
            settings.apply {
              javaScriptEnabled = true
              domStorageEnabled = true
              useWideViewPort = true
              loadWithOverviewMode = true
              setSupportZoom(true)
              builtInZoomControls = true
              displayZoomControls = false
              allowFileAccess = false
              allowContentAccess = false
              mixedContentMode = WebSettings.MIXED_CONTENT_NEVER_ALLOW
              cacheMode = WebSettings.LOAD_DEFAULT
              mediaPlaybackRequiresUserGesture = false
            }
            requestFocus()

            val bridge =
              ProbLabJsBridge(
                onExportCsv = { filename, content ->
                  scope.launch {
                    pendingCsvContent = content
                    createCsvLauncher.launch(filename)
                  }
                },
                onPrintReport = {
                  scope.launch {
                    val pm = ctx.getSystemService(Context.PRINT_SERVICE) as? PrintManager
                    val printed =
                      if (pm != null) {
                        runCatching {
                          val adapter = createPrintDocumentAdapter(printJobName)
                          pm.print(printJobName, adapter, PrintAttributes.Builder().build())
                        }.isSuccess
                      } else {
                        false
                      }
                    if (!printed) {
                      snackbarHostState.showSnackbar(printUnavailableMsg)
                    }
                  }
                },
                onNavState = { sectionId, reportOpen ->
                  scope.launch {
                    activeSection = sectionId
                    isReportOpen = reportOpen
                  }
                },
                onThemeChanged = { isDark, bgHex ->
                  scope.launch {
                    val parsedColor = parseCssColor(bgHex) ?: containerColor
                    containerColor = parsedColor
                    setBackgroundColor(
                      AndroidColor.rgb(
                        (parsedColor.red * 255).toInt(),
                        (parsedColor.green * 255).toInt(),
                        (parsedColor.blue * 255).toInt(),
                      )
                    )
                    onThemeSync(isDark, parsedColor)
                  }
                },
              )
            addJavascriptInterface(bridge, "AndroidBridge")

            webChromeClient =
              object : WebChromeClient() {
                override fun onProgressChanged(view: WebView?, newProgress: Int) {
                  loadProgress = newProgress
                }
              }

            webViewClient =
              object : WebViewClient() {
                override fun shouldInterceptRequest(
                  view: WebView?,
                  request: WebResourceRequest?,
                ): WebResourceResponse? = ProbLabAssets.shouldIntercept(ctx, request?.url)

                override fun onPageFinished(view: WebView?, url: String?) {
                  super.onPageFinished(view, url)
                  hasMainFrameError = false
                  view?.evaluateJavascript(ProbLabAssets.BRIDGE_INJECTION_JS, null)
                }

                override fun onReceivedError(
                  view: WebView?,
                  request: WebResourceRequest?,
                  error: WebResourceError?,
                ) {
                  super.onReceivedError(view, request, error)
                  if (request?.isForMainFrame == true) {
                    hasMainFrameError = true
                  }
                }
              }

            webViewRef = this
            loadUrl(ProbLabAssets.ENTRY_URL)
          }
        },
        update = { webViewRef = it },
      )

      AnimatedVisibility(
        visible = loadProgress in 1..99 && !hasMainFrameError,
        enter = fadeIn(),
        exit = fadeOut(),
        modifier = Modifier.align(Alignment.TopCenter),
      ) {
        LinearProgressIndicator(
          progress = { loadProgress / 100f },
          modifier = Modifier.fillMaxWidth().height(3.dp),
          color = MaterialTheme.colorScheme.primary,
        )
      }

      if (hasMainFrameError) {
        ProbLabErrorState(
          onRetry = {
            hasMainFrameError = false
            webViewRef?.loadUrl(ProbLabAssets.ENTRY_URL)
          },
          modifier = Modifier.fillMaxSize().background(containerColor),
        )
      }
    }
  }
}

@Composable
private fun ProbLabErrorState(onRetry: () -> Unit, modifier: Modifier = Modifier) {
  Box(modifier = modifier.padding(24.dp), contentAlignment = Alignment.Center) {
    Column(
      modifier = Modifier.widthIn(max = 420.dp),
      horizontalAlignment = Alignment.CenterHorizontally,
      verticalArrangement = Arrangement.Center,
    ) {
      Icon(
        imageVector = Icons.Rounded.Warning,
        contentDescription = stringResource(R.string.error_loading),
        tint = MaterialTheme.colorScheme.secondary,
        modifier = Modifier.size(56.dp),
      )
      Spacer(modifier = Modifier.height(16.dp))
      Text(
        text = stringResource(R.string.error_loading),
        style = MaterialTheme.typography.titleMedium,
        color = MaterialTheme.colorScheme.onBackground,
        textAlign = TextAlign.Center,
      )
      Spacer(modifier = Modifier.height(20.dp))
      Button(onClick = onRetry, modifier = Modifier.testTag("retry_button")) {
        Icon(
          imageVector = Icons.Rounded.Refresh,
          contentDescription = null,
          modifier = Modifier.size(18.dp),
        )
        Spacer(modifier = Modifier.size(8.dp))
        Text(text = stringResource(R.string.retry))
      }
    }
  }
}

private fun parseCssColor(value: String): Color? {
  val trimmed = value.trim()
  if (trimmed.isEmpty()) return null
  return runCatching {
    if (trimmed.startsWith("#")) {
      val hex = trimmed.substring(1)
      val normalized =
        when (hex.length) {
          3 -> "#" + hex.map { "$it$it" }.joinToString("")
          4 -> "#" + hex.map { "$it$it" }.joinToString("")
          else -> trimmed
        }
      Color(AndroidColor.parseColor(normalized))
    } else if (trimmed.startsWith("rgb", ignoreCase = true)) {
      val nums =
        trimmed
          .substringAfter("(")
          .substringBefore(")")
          .split(",")
          .mapNotNull { it.trim().toFloatOrNull() }
      if (nums.size >= 3) {
        Color(
          red = (nums[0].toInt().coerceIn(0, 255)) / 255f,
          green = (nums[1].toInt().coerceIn(0, 255)) / 255f,
          blue = (nums[2].toInt().coerceIn(0, 255)) / 255f,
          alpha = if (nums.size >= 4) nums[3].coerceIn(0f, 1f) else 1f,
        )
      } else {
        null
      }
    } else {
      null
    }
  }.getOrNull()
}
