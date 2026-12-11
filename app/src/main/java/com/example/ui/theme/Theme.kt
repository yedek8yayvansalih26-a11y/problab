package com.example.ui.theme

import android.os.Build
import androidx.compose.foundation.isSystemInDarkTheme
import androidx.compose.material3.MaterialTheme
import androidx.compose.material3.darkColorScheme
import androidx.compose.material3.dynamicDarkColorScheme
import androidx.compose.material3.dynamicLightColorScheme
import androidx.compose.material3.lightColorScheme
import androidx.compose.runtime.Composable
import androidx.compose.ui.platform.LocalContext

private val ProbLabDarkColorScheme =
  darkColorScheme(
    primary = ProbLabIndigo,
    onPrimary = ProbLabNavyDark,
    secondary = ProbLabCoral,
    onSecondary = ProbLabNavyDark,
    tertiary = ProbLabGold,
    background = ProbLabNavyDark,
    onBackground = ProbLabTextDark,
    surface = ProbLabSurfaceDark,
    onSurface = ProbLabTextDark,
    onSurfaceVariant = ProbLabMutedDark,
  )

private val ProbLabLightColorScheme =
  lightColorScheme(
    primary = ProbLabIndigoLight,
    onPrimary = ProbLabSurfaceLight,
    secondary = ProbLabCoralLight,
    onSecondary = ProbLabSurfaceLight,
    tertiary = ProbLabGold,
    background = ProbLabBgLight,
    onBackground = ProbLabTextLight,
    surface = ProbLabSurfaceLight,
    onSurface = ProbLabTextLight,
  )

@Composable
fun ProbLabTheme(
  darkTheme: Boolean = isSystemInDarkTheme(),
  dynamicColor: Boolean = false,
  content: @Composable () -> Unit,
) {
  val colorScheme =
    when {
      dynamicColor && Build.VERSION.SDK_INT >= Build.VERSION_CODES.S -> {
        val context = LocalContext.current
        if (darkTheme) dynamicDarkColorScheme(context) else dynamicLightColorScheme(context)
      }
      darkTheme -> ProbLabDarkColorScheme
      else -> ProbLabLightColorScheme
    }

  MaterialTheme(colorScheme = colorScheme, typography = Typography, content = content)
}
