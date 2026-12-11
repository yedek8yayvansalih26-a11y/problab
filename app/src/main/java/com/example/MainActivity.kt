package com.example

import android.graphics.Color as AndroidColor
import android.os.Bundle
import androidx.activity.ComponentActivity
import androidx.activity.SystemBarStyle
import androidx.activity.compose.setContent
import androidx.activity.enableEdgeToEdge
import androidx.compose.runtime.LaunchedEffect
import androidx.compose.runtime.getValue
import androidx.compose.runtime.mutableStateOf
import androidx.compose.runtime.setValue
import com.example.ui.ProbLabScreen
import com.example.ui.theme.ProbLabTheme

class MainActivity : ComponentActivity() {
  private var isDarkTheme by mutableStateOf(true)

  override fun onCreate(savedInstanceState: Bundle?) {
    super.onCreate(savedInstanceState)
    applySystemBarStyle(dark = true)

    setContent {
      LaunchedEffect(isDarkTheme) { applySystemBarStyle(dark = isDarkTheme) }

      ProbLabTheme(darkTheme = isDarkTheme) {
        ProbLabScreen(onThemeSync = { dark, _ -> isDarkTheme = dark })
      }
    }
  }

  private fun applySystemBarStyle(dark: Boolean) {
    val barStyle =
      if (dark) {
        SystemBarStyle.dark(AndroidColor.TRANSPARENT)
      } else {
        SystemBarStyle.light(AndroidColor.TRANSPARENT, AndroidColor.TRANSPARENT)
      }
    enableEdgeToEdge(statusBarStyle = barStyle, navigationBarStyle = barStyle)
  }
}
